import 'dart:math';

class LatLng {
  final double lat, lng;

  const LatLng(this.lat, this.lng);
}

class TimedPoint {
  final LatLng p;

  /// Seconds since epoch (or any monotonic seconds); used for dt.
  final double t;

  /// Optional device heading in degrees [0,360).
  final double? headingDeg;

  /// Optional speed in m/s.
  final double? speed;

  /// Optional reported GPS accuracy (1-sigma) in meters.
  final double? accuracy;

  const TimedPoint(this.p, this.t, {this.headingDeg, this.speed, this.accuracy});
}

/// Road node and edge (polyline centerline). All meters are implicit in geodesic funcs.
class RoadNode {
  final int id;
  final LatLng p;

  const RoadNode(this.id, this.p);
}

class RoadEdge {
  final int id;
  final int u, v; // node ids (u -> v is the forward direction)
  final List<LatLng> shape; // polyline from node u to node v
  final bool oneway; // if true, only u->v
  final int priority; // 1=residential, 2=primary, etc. (bias only)
  double? _len;

  RoadEdge(this.id, this.u, this.v, this.shape, {this.oneway = false, this.priority = 1});

  double get length => _len ??= _polylineLen(shape);
}

/// Lightweight road graph (adj lists on node ids).
class RoadGraph {
  final Map<int, RoadNode> nodes;
  final List<RoadEdge> edges;
  final Map<int, List<_Adj>> adj = {};

  RoadGraph(this.nodes, this.edges) {
    for (final e in edges) {
      adj.putIfAbsent(e.u, () => []).add(_Adj(e.v, e.id, e.length));
      if (!e.oneway) adj.putIfAbsent(e.v, () => []).add(_Adj(e.u, e.id, e.length));
    }
  }
}

/// Convenience builder: make a graph from raw line segments that may share endpoints.
/// Endpoints within `snapMeters` are merged into the same node.
class RoadGraphBuilder {
  final double snapMeters;

  RoadGraphBuilder({this.snapMeters = 3.0});

  RoadGraph build(List<RawSeg> segs) {
    // Cluster endpoints to nodes by spatial hashing
    final nodes = <int, RoadNode>{};
    final keyToNodeId = <String, int>{};
    int nextNodeId = 1;
    String _key(LatLng p) {
      // ~1m cell (lat), and ~1m lon cell scaled by cos(lat)
      final scale = cos(_toRad(p.lat)).abs().clamp(0.01, 1.0);
      final latKey = (p.lat * 1e5).round();
      final lngKey = (p.lng * 1e5 * scale).round();
      return '$latKey:$lngKey';
    }

    int _nodeIdFor(LatLng p) {
      final k = _key(p);
      return keyToNodeId.putIfAbsent(k, () {
        final id = nextNodeId++;
        nodes[id] = RoadNode(id, p);
        return id;
      });
    }

    final edges = <RoadEdge>[];
    int nextEdgeId = 1;
    for (final s in segs) {
      final u = _nodeIdFor(s.shape.first);
      final v = _nodeIdFor(s.shape.last);
      edges.add(RoadEdge(nextEdgeId++, u, v, s.shape, oneway: s.oneway, priority: s.priority));
    }
    return RoadGraph(nodes, edges);
  }
}

/// Raw segment container for the builder.
class RawSeg {
  final List<LatLng> shape;
  final bool oneway;
  final int priority;

  RawSeg(this.shape, {this.oneway = false, this.priority = 1});
}

/// Return object for both algorithms.
class MapMatchResult {
  final List<LatLng> snapped; // snapped points (same length as inputs)
  final List<int?> matchedEdgeIds; // selected edge per point when available (HMM); PF may null
  final double avgConfidence; // 0..1 heuristic
  MapMatchResult(this.snapped, this.matchedEdgeIds, this.avgConfidence);
}

/// Choose algorithm at runtime.
enum MatchMode { hmm, particleFilter }

/// Bundled configuration (with sane defaults).
class MatchConfig {
  // Candidate generation
  final double candidateRadiusMeters; // search radius per fix
  final int maxCandidatesPerFix; // top-k
  // HMM (Newson–Krumm) params
  final double sigmaZ; // GPS noise std (m)
  final double beta; // transition scale (m)
  final double dijkstraCapMeters; // cap local routing search
  // PF params
  final int particles;
  final double resampleNeffRatio; // resample when Neff < ratio*N
  final int maxNodeDegree; // clamp fan-out at intersections
  final int randomSeed;

  const MatchConfig({
    this.candidateRadiusMeters = 80,
    this.maxCandidatesPerFix = 8,
    this.sigmaZ = 8,
    this.beta = 30,
    this.dijkstraCapMeters = 800,
    this.particles = 120,
    this.resampleNeffRatio = 0.6,
    this.maxNodeDegree = 12,
    this.randomSeed = 1337,
  });
}

/// ======= Public entry point =======

class MapMatcher {
  final RoadGraph graph;
  final MatchConfig cfg;

  MapMatcher(this.graph, {this.cfg = const MatchConfig()});

  MapMatchResult match(List<TimedPoint> fixes, {MatchMode mode = MatchMode.hmm}) {
    if (fixes.isEmpty) return MapMatchResult(const [], const [], 0);
    switch (mode) {
      case MatchMode.hmm:
        return _HMM(graph, cfg).match(fixes);
      case MatchMode.particleFilter:
        return _PF(graph, cfg).match(fixes);
    }
  }
}

/// ======= HMM (Viterbi) per Newson–Krumm =======

class _HMM {
  final RoadGraph g;
  final MatchConfig cfg;

  _HMM(this.g, this.cfg);

  MapMatchResult match(List<TimedPoint> fixes) {
    final stepGc = <double>[];
    for (var i = 1; i < fixes.length; i++) stepGc.add(_haversine(fixes[i - 1].p, fixes[i].p));

    // Candidates per fix
    final trellis = <List<_Cand>>[];
    for (final tp in fixes) {
      final cands = _candidatesFor(tp);
      if (cands.isEmpty) {
        trellis.add([_Cand(_Proj.nullProj(tp.p))..cost = 0]);
      } else {
        for (final c in cands) {
          // Emission −log p ~ d^2/(2σ^2) + const
          c.cost = (c.pr.dist * c.pr.dist) / (2 * cfg.sigmaZ * cfg.sigmaZ) + log(max(cfg.sigmaZ, 1e-3));
          // Tiny heading gate (optional): if heading known and wildly off, nudge up cost
          if (tp.headingDeg != null && c.edgeHeadingDeg != null) {
            final dh = _angleDiffDeg(tp.headingDeg!, c.edgeHeadingDeg!);
            if (dh > 100) c.cost += 2.0; // gentle push away
          }
        }
        trellis.add(cands);
      }
    }

    // Viterbi DP with network-aware transitions
    for (var i = 1; i < trellis.length; i++) {
      final prev = trellis[i - 1], curr = trellis[i];
      for (var j = 0; j < curr.length; j++) {
        var best = double.infinity;
        int? arg;
        for (var kIdx = 0; kIdx < prev.length; kIdx++) {
          final trans = _transition(prev[kIdx].pr, curr[j].pr, stepGc[i - 1]);
          final tot = prev[kIdx].cost + trans + curr[j].cost;
          if (tot < best) {
            best = tot;
            arg = kIdx;
          }
        }
        curr[j].cost = best;
        curr[j].prev = arg;
      }
    }

    // Backtrack
    var last = trellis.last, idx = 0, best = last[0].cost;
    for (var j = 1; j < last.length; j++) {
      if (last[j].cost < best) {
        best = last[j].cost;
        idx = j;
      }
    }

    final snapped = <LatLng>[];
    final edges = <int?>[];
    double confSum = 0;
    for (int i = trellis.length - 1; i >= 0; i--) {
      final c = trellis[i][idx];
      snapped.insert(0, c.pr.snapped);
      edges.insert(0, c.pr.edgeId >= 0 ? c.pr.edgeId : null);
      confSum += exp(-c.pr.dist / max(cfg.sigmaZ, 1)); // crude confidence from emission
      idx = c.prev ?? 0;
    }
    return MapMatchResult(snapped, edges, confSum / snapped.length);
  }

  List<_Cand> _candidatesFor(TimedPoint tp) {
    final list = <_Proj>[];
    for (final e in g.edges) {
      final pr = _projectToEdge(tp.p, e);
      if (pr.dist <= cfg.candidateRadiusMeters) list.add(pr);
    }
    list.sort((a, b) => a.dist.compareTo(b.dist));
    return list.take(cfg.maxCandidatesPerFix).map((p) => _Cand(p)).toList();
  }

  double _transition(_Proj a, _Proj b, double gcDist) {
    if (a.isNull || b.isNull) return 0.2 * gcDist / max(cfg.beta, 1);
    final route = _routeDistanceBetween(a, b, g, cfg.dijkstraCapMeters);
    final d = route.isFinite ? (route - gcDist).abs() : gcDist + 80;
    return d / max(cfg.beta, 1); // proportional to −log Exp(d|β)
  }
}

/// Candidate & projection
class _Cand {
  final _Proj pr;
  double cost = 0;
  int? prev;
  double? edgeHeadingDeg;

  _Cand(this.pr) {
    edgeHeadingDeg = pr.edgeHeadingDeg;
  }
}

class _Proj {
  final int edgeId; // -1 for null
  final LatLng snapped;
  final double dist; // point→polyline distance (m)
  final double off; // along-edge offset (m)
  final double edgeLen; // (m)
  final int u, v; // edge endpoints
  final bool isNull;
  final double? edgeHeadingDeg;

  _Proj(this.edgeId, this.snapped, this.dist, this.off, this.edgeLen, this.u, this.v, {this.isNull = false, this.edgeHeadingDeg});

  _Proj.nullProj(LatLng p) : edgeId = -1, snapped = p, dist = 0, off = 0, edgeLen = 1, u = -1, v = -1, isNull = true, edgeHeadingDeg = null;
}

/// ======= Particle Filter (online tracking) =======

class _PF {
  final RoadGraph g;
  final MatchConfig cfg;
  late final Random _rng;

  _PF(this.g, this.cfg) {
    _rng = Random(cfg.randomSeed);
  }

  MapMatchResult match(List<TimedPoint> fixes) {
    // Init particles around first fix using nearest candidates
    final initCands = _nearestCandidates(fixes.first.p, cfg.candidateRadiusMeters, cfg.maxCandidatesPerFix);
    if (initCands.isEmpty) {
      // fallback: return raw points
      return MapMatchResult(fixes.map((f) => f.p).toList(), List.filled(fixes.length, null), 0.2);
    }
    final particles = <_Particle>[];
    for (var i = 0; i < cfg.particles; i++) {
      final pr = initCands[i % initCands.length];
      final tEdge = pr.off / max(pr.edgeLen, 1);
      particles.add(_Particle(pr.edgeId, tEdge, weight: 1.0 / cfg.particles));
    }

    final out = <LatLng>[];
    // First estimate
    out.add(_weightedMean(particles));

    for (var i = 1; i < fixes.length; i++) {
      final a = fixes[i - 1], b = fixes[i];
      final dt = max(1e-3, b.t - a.t);
      final obsDist = _haversine(a.p, b.p);
      final move = (b.speed ?? a.speed ?? (obsDist / dt)).clamp(0.0, 100.0); // m/s sanity
      final s = move * dt;

      // Predict
      for (final p in particles) {
        _advanceParticle(p, s);
      }

      // Update (likelihood of GPS)
      double sumW = 0;
      for (final p in particles) {
        final pos = _posOnEdge(p.edgeId, p.t);
        final d = _haversine(pos, b.p);
        final sig = max(cfg.sigmaZ, b.accuracy ?? cfg.sigmaZ);
        // Gaussian
        p.weight = exp(-(d * d) / (2 * sig * sig));
        sumW += p.weight;
      }
      if (sumW <= 0) {
        // Degenerate: reset weights uniform
        for (final p in particles) {
          p.weight = 1.0 / cfg.particles;
        }
      } else {
        for (final p in particles) p.weight /= sumW;
      }

      // Resample if Neff too low
      final neff = 1.0 / particles.fold(0.0, (s, p) => s + p.weight * p.weight);
      if (neff < cfg.resampleNeffRatio * cfg.particles) {
        _systematicResample(particles);
      }

      out.add(_weightedMean(particles));
    }

    // PF doesn’t guarantee an edge per fix (we could take MAP particle but keep simple)
    final conf = _confidenceFromSpread(particles);
    return MapMatchResult(out, List.filled(out.length, null), conf);
  }

  void _advanceParticle(_Particle p, double s) {
    // Move along current edge; if we hit the end, pick a next edge from the node.
    var remain = s;
    while (remain > 0) {
      final e = _edgeById(p.edgeId)!;
      final edgeLen = e.length;
      // distance left to the end in current direction (assuming forward u->v)
      var left = (1.0 - p.t) * edgeLen;
      if (remain <= left + 1e-6) {
        p.t += remain / edgeLen;
        break;
      }
      // consume and step into next edge
      remain -= left;
      // choose outgoing edges from node v
      final outs = g.adj[e.v] ?? const <_Adj>[];
      if (outs.isEmpty) {
        p.t = 1.0;
        break;
      }
      // Clamp degree and probabilistically pick based on "straightness"
      final limited = outs.take(cfg.maxNodeDegree).toList();
      final weights = <double>[];
      for (final a in limited) {
        final nextE = _edgeById(a.edgeId)!;
        final ang = _turnAngle(e, nextE); // degrees (0=straight)
        final w = exp(-ang / 45.0) * (1.0 + 0.15 * max(0, nextE.priority - 1));
        weights.add(w);
      }
      final pick = _sampleCategorical(weights);
      final chosen = limited[pick];
      p.edgeId = chosen.edgeId;
      p.t = 0.0; // enter at start
    }
  }

  // Utilities
  LatLng _posOnEdge(int edgeId, double t) {
    final e = _edgeById(edgeId)!;
    final s = e.shape;
    final L = e.length;
    var want = t.clamp(0.0, 1.0) * L;
    for (var i = 1; i < s.length; i++) {
      final seg = _haversine(s[i - 1], s[i]);
      if (want <= seg) {
        final f = want / seg;
        return LatLng(s[i - 1].lat + f * (s[i].lat - s[i - 1].lat), s[i - 1].lng + f * (s[i].lng - s[i - 1].lng));
      }
      want -= seg;
    }
    return s.last;
  }

  RoadEdge? _edgeById(int id) => g.edges.firstWhere((e) => e.id == id, orElse: () => null as RoadEdge);

  int _sampleCategorical(List<double> w) {
    final total = w.fold(0.0, (s, x) => s + x);
    var r = _rng.nextDouble() * max(total, 1e-9);
    for (var i = 0; i < w.length; i++) {
      r -= w[i];
      if (r <= 0) return i;
    }
    return w.length - 1;
  }

  LatLng _weightedMean(List<_Particle> parts) {
    var la = 0.0, lo = 0.0, sw = 0.0;
    for (final p in parts) {
      final pos = _posOnEdge(p.edgeId, p.t);
      la += pos.lat * p.weight;
      lo += pos.lng * p.weight;
      sw += p.weight;
    }
    if (sw <= 0) return _posOnEdge(parts.first.edgeId, parts.first.t);
    return LatLng(la / sw, lo / sw);
  }

  double _confidenceFromSpread(List<_Particle> parts) {
    // inverse spread: map 0..∞ meters variance -> 0..1
    final mean = _weightedMean(parts);
    var varMeters = 0.0, sw = 0.0;
    for (final p in parts) {
      final pos = _posOnEdge(p.edgeId, p.t);
      final d = _haversine(pos, mean);
      varMeters += p.weight * d * d;
      sw += p.weight;
    }
    final std = sqrt(varMeters / max(sw, 1e-9));
    return (1.0 / (1.0 + std / 30.0)).clamp(0.0, 1.0);
  }

  List<_Proj> _nearestCandidates(LatLng p, double radius, int k) {
    final list = <_Proj>[];
    for (final e in g.edges) {
      final pr = _projectToEdge(p, e);
      if (pr.dist <= radius) list.add(pr);
    }
    list.sort((a, b) => a.dist.compareTo(b.dist));
    return list.take(k).toList();
  }
}

class _Particle {
  int edgeId;
  double t;
  double weight;

  _Particle(this.edgeId, this.t, {this.weight = 1.0});
}

/// ======= Geometry, projection & routing shared =======

double _polylineLen(List<LatLng> s) {
  var L = 0.0;
  for (var i = 1; i < s.length; i++) L += _haversine(s[i - 1], s[i]);
  return L;
}

_Proj _projectToEdge(LatLng p, RoadEdge e) {
  var bestD = double.infinity, bestOff = 0.0, bestPt = e.shape.first, cum = 0.0, headDeg = _bearingDeg(e.shape.first, e.shape.last);
  for (var i = 1; i < e.shape.length; i++) {
    final a = e.shape[i - 1], b = e.shape[i];
    final pr = _projectPointToSegment(p, a, b);
    final d = _haversine(p, pr.snapped);
    if (d < bestD) {
      bestD = d;
      bestOff = cum + pr.t * _haversine(a, b);
      bestPt = pr.snapped;
    }
    cum += _haversine(a, b);
  }
  return _Proj(e.id, bestPt, bestD, bestOff, e.length, e.u, e.v, edgeHeadingDeg: headDeg);
}

class _SegProj {
  final LatLng snapped;
  final double t;

  _SegProj(this.snapped, this.t);
}

_SegProj _projectPointToSegment(LatLng p, LatLng a, LatLng b) {
  final lat0 = _toRad(p.lat);
  double x(double lon) => _toRad(lon - p.lng) * cos(lat0);
  double y(double lat) => _toRad(lat - p.lat);
  final ax = x(a.lng), ay = y(a.lat), bx = x(b.lng), by = y(b.lat);
  final abx = bx - ax, aby = by - ay, apx = -ax, apy = -ay;
  final ab2 = abx * abx + aby * aby;
  final t = ab2 == 0 ? 0.0 : ((apx * abx + apy * aby) / ab2).clamp(0.0, 1.0);
  final sx = ax + t * abx, sy = ay + t * aby;
  final lat = p.lat + _toDeg(sy);
  final lng = p.lng + _toDeg(sx / cos(lat0));
  return _SegProj(LatLng(lat, lng), t);
}

double _haversine(LatLng a, LatLng b) {
  const R = 6371000.0;
  final dLat = _toRad(b.lat - a.lat), dLng = _toRad(b.lng - a.lng);
  final la1 = _toRad(a.lat), la2 = _toRad(b.lat);
  final h = sin(dLat / 2) * sin(dLat / 2) + cos(la1) * cos(la2) * sin(dLng / 2) * sin(dLng / 2);
  return 2 * R * atan2(sqrt(h), sqrt(1 - h));
}

double _bearingDeg(LatLng a, LatLng b) {
  final la1 = _toRad(a.lat), la2 = _toRad(b.lat), dLng = _toRad(b.lng - a.lng);
  final y = sin(dLng) * cos(la2), x = cos(la1) * sin(la2) - sin(la1) * cos(la2) * cos(dLng);
  return (_toDeg(atan2(y, x)) + 360) % 360;
}

double _turnAngle(RoadEdge from, RoadEdge to) {
  final h1 = _bearingDeg(from.shape.first, from.shape.last);
  final h2 = _bearingDeg(to.shape.first, to.shape.last);
  return _angleDiffDeg(h1, h2);
}

double _angleDiffDeg(double a, double b) {
  var d = (a - b) % 360.0;
  if (d < -180) d += 360;
  if (d > 180) d -= 360;
  return d.abs();
}

double _toRad(double d) => d * pi / 180.0;

double _toDeg(double r) => r * 180.0 / pi;

/// Dijkstra from A-proj to B-proj via endpoints, with partial lengths.
double _routeDistanceBetween(_Proj a, _Proj b, RoadGraph g, double cap) {
  final fromAtoU = a.off;
  final fromAtoV = a.edgeLen - a.off;
  final toBfromU = b.off;
  final toBfromV = b.edgeLen - b.off;

  final start = <int, double>{a.u: fromAtoU, a.v: fromAtoV};
  final dist = <int, double>{};
  final pq = _MinPQ();
  start.forEach((n, c) {
    dist[n] = c;
    pq.push(c, n);
  });

  double bestToU = double.infinity, bestToV = double.infinity;
  while (pq.isNotEmpty) {
    final cur = pq.pop();
    final u = cur.node;
    final du = cur.key;
    if (du > cap) break;
    if (du != dist[u]) continue;
    if (u == b.u) bestToU = min(bestToU, du);
    if (u == b.v) bestToV = min(bestToV, du);
    if (bestToU.isFinite && bestToV.isFinite && du > min(bestToU, bestToV)) break;

    for (final aij in g.adj[u] ?? const <_Adj>[]) {
      final alt = du + aij.w;
      if (alt < (dist[aij.to] ?? double.infinity)) {
        dist[aij.to] = alt;
        pq.push(alt, aij.to);
      }
    }
  }

  final cand1 = bestToU.isFinite ? bestToU + toBfromU : double.infinity;
  final cand2 = bestToV.isFinite ? bestToV + toBfromV : double.infinity;
  return min(cand1, cand2);
}

class _Adj {
  final int to, edgeId;
  final double w;

  _Adj(this.to, this.edgeId, this.w);
}

class _NodeKey {
  final double key;
  final int node;

  _NodeKey(this.key, this.node);
}

class _MinPQ {
  final List<_NodeKey> _h = [];

  bool get isNotEmpty => _h.isNotEmpty;

  void push(double key, int node) {
    _h.add(_NodeKey(key, node));
    _up(_h.length - 1);
  }

  _NodeKey pop() {
    final r = _h.first;
    final last = _h.removeLast();
    if (_h.isNotEmpty) {
      _h[0] = last;
      _down(0);
    }
    return r;
  }

  void _up(int i) {
    while (i > 0) {
      final p = (i - 1) >> 1;
      if (_h[p].key <= _h[i].key) break;
      final t = _h[p];
      _h[p] = _h[i];
      _h[i] = t;
      i = p;
    }
  }

  void _down(int i) {
    final n = _h.length;
    while (true) {
      int l = 2 * i + 1, r = l + 1, m = i;
      if (l < n && _h[l].key < _h[m].key) m = l;
      if (r < n && _h[r].key < _h[m].key) m = r;
      if (m == i) break;
      final t = _h[m];
      _h[m] = _h[i];
      _h[i] = t;
      i = m;
    }
  }
}

void _systematicResample(List<_Particle> particles) {
  final int n = particles.length;
  if (n == 0) return;

  // 1) Normalize weights robustly
  double sumW = 0.0;
  for (final p in particles) {
    final w = p.weight.isFinite ? p.weight : 0.0;
    sumW += w;
  }
  final double uniformW = n > 0 ? 1.0 / n : 0.0;
  if (sumW <= 0 || !sumW.isFinite) {
    for (final p in particles) {
      p.weight = uniformW;
    }
    return;
  }

  final normW = List<double>.generate(n, (i) {
    final w = particles[i].weight.isFinite ? particles[i].weight : 0.0;
    return w / sumW;
  });

  // 2) Build CDF
  final cdf = List<double>.filled(n, 0.0);
  double c = 0.0;
  for (int i = 0; i < n; i++) {
    c += normW[i];
    cdf[i] = c;
  }
  cdf[n - 1] = 1.0; // guard

  // 3) Systematic thresholds (use local RNG to avoid _rng scope issues)
  final double step = 1.0 / n;
  final double u0 = Random().nextDouble() * step;

  // 4) Resample indices
  // final seedEdge = particles.edgeId;
  // final seedT = particles.t;
  // final newParts = List<_Particle>.generate(n, (_) => _Particle(seedEdge, seedT, weight: step), growable: false);
  if (particles.isEmpty) return;
  final seed = particles.first; // same as particles
  final seedEdge = seed.edgeId;
  final seedT = seed.t;
  final newParts = List<_Particle>.generate(n, (_) => _Particle(seedEdge, seedT, weight: step), growable: false);
  int i = 0;
  for (int m = 0; m < n; m++) {
    final double u = u0 + m * step;
    while (i < n - 1 && u > cdf[i]) {
      i++;
    }
    final src = particles[i];
    newParts[m] = _Particle(src.edgeId, src.t, weight: step); // uniform weights after resample
  }

  // 5) Replace in-place
  for (int m = 0; m < n; m++) {
    particles[m] = newParts[m];
  }
}
