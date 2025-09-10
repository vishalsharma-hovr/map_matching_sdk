import 'dart:math';

/// ===== Public data types =====
class LatLng {
  final double lat, lng;
  const LatLng(this.lat, this.lng);
}

class TimedFix {
  final LatLng p;
  final double t; // seconds (monotonic or epoch)
  final double? heading; // deg [0,360)
  final double? speed; // m/s
  final double? accuracy; // meters (1-sigma)
  const TimedFix(this.p, this.t, {this.heading, this.speed, this.accuracy});
}

class RoadNode {
  final int id;
  final LatLng p;
  const RoadNode(this.id, this.p);
}

class RoadEdge {
  final int id;
  final int u, v;
  final List<LatLng> shape;
  final bool oneway;
  final int priority; // 1=residential, 2=primary, ...
  double? _len;
  double get length => _len ??= _polyLen(shape);
  RoadEdge(this.id, this.u, this.v, this.shape, {this.oneway = false, this.priority = 1});
}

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

class _Adj {
  final int to, edgeId;
  final double w;
  _Adj(this.to, this.edgeId, this.w);
}

/// Route constraint: either a polygon corridor or a polyline with bufferMeters
class RouteConstraint {
  final List<LatLng> polygon; // closed ring or will be closed
  const RouteConstraint._(this.polygon);

  static RouteConstraint fromPolygon(List<LatLng> ring) {
    if (ring.isEmpty) throw ArgumentError('polygon empty');
    final closed = List<LatLng>.from(ring);
    if (closed.first.lat != closed.last.lat || closed.first.lng != closed.last.lng) {
      closed.add(closed.first);
    }
    return RouteConstraint._(closed);
  }

  /// Build a simple corridor polygon as a buffered polyline (mitered ends).
  /// Buffer uses a crude local ENU (equirectangular) expansion—adequate for <= few km.
  static RouteConstraint fromPolylineBuffer(List<LatLng> line, double bufferMeters) {
    if (line.length < 2) throw ArgumentError('polyline too short');
    final left = <LatLng>[], right = <LatLng>[];
    for (var i = 0; i < line.length - 1; i++) {
      final a = line[i], b = line[i + 1];
      final dx = _dx(a, b), dy = _dy(a, b, refLat: a.lat);
      final L = sqrt(dx * dx + dy * dy) + 1e-9;
      final nx = -dy / L, ny = dx / L; // left normal
      final off = bufferMeters;
      // Offset endpoints locally and convert back to lat/lng
      LatLng _off(LatLng p, double sgn) {
        final ox = (sgn * off * nx), oy = (sgn * off * ny);
        final lng = p.lng + _toDeg(ox / _mx(p.lat));
        final lat = p.lat + _toDeg(oy / _my());
        return LatLng(lat, lng);
      }

      left.add(_off(a, 1));
      right.add(_off(a, -1));
      if (i == line.length - 2) {
        left.add(_off(b, 1));
        right.add(_off(b, -1));
      }
    }
    final ring = <LatLng>[]
      ..addAll(left)
      ..addAll(right.reversed);
    return fromPolygon(ring);
  }

  bool contains(LatLng p) {
    // Ray casting in lon/lat plane (good enough for small corridors)
    var cnt = 0;
    for (var i = 1; i < polygon.length; i++) {
      final a = polygon[i - 1], b = polygon[i];
      final cond = ((a.lat > p.lat) != (b.lat > p.lat)) && (p.lng < (b.lng - a.lng) * (p.lat - a.lat) / (b.lat - a.lat + 1e-12) + a.lng);
      if (cond) cnt++;
    }
    return (cnt & 1) == 1;
  }
}

/// ===== Spatial index: uniform grid (fast & tiny) =====
/// Divides world into cells of ~cellMeters. Query 3x3 etc. buckets near a point.
class GeoGridIndex {
  final double cellMeters;
  final Map<_CellKey, List<int>> _edgeIdsByCell = {};
  final List<RoadEdge> _edges;
  GeoGridIndex(this._edges, {this.cellMeters = 180}) {
    for (final e in _edges) _indexEdge(e);
  }

  List<int> query(LatLng p, double radiusMeters) {
    final r = max(radiusMeters, 1.0);
    final cs = cellMeters;
    final dLat = r / _my(); // deg
    final dLng = r / _mx(p.lat); // deg
    final minLat = p.lat - dLat, maxLat = p.lat + dLat;
    final minLng = p.lng - dLng, maxLng = p.lng + dLng;
    final res = <int>{};
    final minI = _row(minLat, cs), maxI = _row(maxLat, cs);
    final minJ = _col(minLng, cs, p.lat), maxJ = _col(maxLng, cs, p.lat);
    for (var i = minI; i <= maxI; i++) {
      for (var j = minJ; j <= maxJ; j++) {
        final ids = _edgeIdsByCell[_CellKey(i, j)];
        if (ids != null) res.addAll(ids);
      }
    }
    return res.toList(growable: false);
  }

  void _indexEdge(RoadEdge e) {
    // Index edge bbox expanded by ~one cell to keep it simple
    double minLat = double.infinity, minLng = double.infinity, maxLat = -double.infinity, maxLng = -double.infinity;
    for (final p in e.shape) {
      minLat = min(minLat, p.lat);
      minLng = min(minLng, p.lng);
      maxLat = max(maxLat, p.lat);
      maxLng = max(maxLng, p.lng);
    }
    final pad = (cellMeters * 0.6);
    final minI = _row(minLat - pad / _my(), cellMeters), maxI = _row(maxLat + pad / _my(), cellMeters);
    // use mid-lat scale for lng quantization
    final midLat = (minLat + maxLat) / 2;
    final minJ = _col(minLng - pad / _mx(midLat), cellMeters, midLat);
    final maxJ = _col(maxLng + pad / _mx(midLat), cellMeters, midLat);
    for (var i = minI; i <= maxI; i++) {
      for (var j = minJ; j <= maxJ; j++) {
        _edgeIdsByCell.putIfAbsent(_CellKey(i, j), () => []).add(e.id);
      }
    }
  }

  static int _row(double lat, double cellM) => (lat / _toDeg(cellM / _my())).floor();
  static int _col(double lng, double cellM, double refLat) => (lng / _toDeg(cellM / _mx(refLat))).floor();
}

class _CellKey {
  final int i, j;
  const _CellKey(this.i, this.j);
  @override
  bool operator ==(Object o) => o is _CellKey && o.i == i && o.j == j;
  @override
  int get hashCode => i * 73856093 ^ j * 19349663;
}

/// ===== Config & result =====
enum MatchMode { auto, routeOnly, hmmOnly }

class MatcherConfig {
  final double candidateRadiusMeters; // 60–100m urban
  final int maxCandidatesPerFix; // 6–8 good start
  final double sigmaZ; // GPS std (m) 4–10
  final double beta; // transition scale (m) 20–50
  final double dijkstraCapMeters; // 600–800
  final double routeSnapMaxDistance; // off-route threshold (m)
  final double routeSnapMaxHeadingDiff; // deg, when speed > 2 m/s
  final double gridCellMeters; // spatial index cell
  const MatcherConfig({
    this.candidateRadiusMeters = 80,
    this.maxCandidatesPerFix = 8,
    this.sigmaZ = 8,
    this.beta = 30,
    this.dijkstraCapMeters = 800,
    this.routeSnapMaxDistance = 25,
    this.routeSnapMaxHeadingDiff = 70,
    this.gridCellMeters = 180,
  });
}

class MatchResult {
  final List<LatLng> snapped;
  final List<int?> edgeIds; // matched edge per fix (null in routeOnly)
  final double avgConfidence; // 0..1 heuristic
  final bool routeUsed; // true if route snapping handled it
  const MatchResult(this.snapped, this.edgeIds, this.avgConfidence, this.routeUsed);
}

/// ===== Main entry point =====
class MapMatcher {
  final RoadGraph graph;
  final GeoGridIndex index;
  final MatcherConfig cfg;
  MapMatcher(this.graph, {MatcherConfig cfg = const MatcherConfig()}) : cfg = cfg, index = GeoGridIndex(graph.edges, cellMeters: cfg.gridCellMeters);

  MatchResult match(List<TimedFix> fixes, {MatchMode mode = MatchMode.auto, RouteConstraint? route}) {
    if (fixes.isEmpty) return const MatchResult([], [], 0, false);

    // 1) Route snapping if allowed and route provided
    if ((mode == MatchMode.auto || mode == MatchMode.routeOnly) && route != null) {
      final r = _snapToRouteOrDetectOffroute(fixes, route);
      if (r.routeUsed || mode == MatchMode.routeOnly) return r;
      // else fall through to HMM
    }

    // 2) HMM map-matching using spatial index
    final rHmm = _hmmMatch(fixes);
    return MatchResult(rHmm.snapped, rHmm.edgeIds, rHmm.avgConfidence, false);
  }

  /// ===== Route snapping with off-route detection =====
  MatchResult _snapToRouteOrDetectOffroute(List<TimedFix> fixes, RouteConstraint route) {
    final snapped = <LatLng>[];
    var confidence = 0.0;
    var offRoute = false;

    for (var i = 0; i < fixes.length; i++) {
      final p = fixes[i].p;
      if (!route.contains(p)) {
        offRoute = true;
        break;
      } // outside corridor immediately

      // project to nearest segment of the polygon boundary or a centerline proxy
      // For robustness, project to closest edge of polygon ring; if you have the original route polyline, use that instead.
      final proj = _nearestOnPolyline(p, route.polygon);
      final d = _haversine(p, proj.point);
      // Heading check (only when moving)
      var headingOk = true;
      final h = fixes[i].heading;
      if (h != null && i > 0 && fixes[i].speed != null && fixes[i].speed! > 2) {
        final tang = _bearingDeg(proj.segA, proj.segB);
        final dh = _angleDiffDeg(h, tang);
        headingOk = dh <= cfg.routeSnapMaxHeadingDiff;
      }
      if (d > cfg.routeSnapMaxDistance || !headingOk) {
        offRoute = true;
        break;
      }

      snapped.add(proj.point);
      // crude confidence
      final acc = fixes[i].accuracy ?? cfg.sigmaZ;
      confidence += exp(-d / max(5.0, acc));
    }

    if (!offRoute && snapped.length == fixes.length) {
      return MatchResult(snapped, List.filled(fixes.length, null), confidence / snapped.length, true);
    }
    // Off-route → fall back to HMM
    return const MatchResult([], [], 0, false);
  }

  /// ===== HMM (Viterbi) per Newson–Krumm =====
  MatchResult _hmmMatch(List<TimedFix> fixes) {
    final stepGC = <double>[];
    for (var i = 1; i < fixes.length; i++) stepGC.add(_haversine(fixes[i - 1].p, fixes[i].p));

    final trellis = <List<_Cand>>[];

    for (final fx in fixes) {
      final edgeIds = index.query(fx.p, cfg.candidateRadiusMeters);
      final cands = <_Cand>[];
      for (final id in edgeIds) {
        final e = graph.edges[id - 1]; // ids 1-based in builder
        final pr = _projectToEdge(fx.p, e);
        if (pr.dist <= cfg.candidateRadiusMeters) cands.add(_Cand(pr));
      }
      if (cands.isEmpty) {
        trellis.add([_Cand(_Proj.nullProj(fx.p))..cost = 0]);
      } else {
        cands.sort((a, b) => a.pr.dist.compareTo(b.pr.dist));
        final top = cands.take(cfg.maxCandidatesPerFix).toList();
        for (final c in top) {
          // Emission cost: d^2 / (2 σ^2) + const
          c.cost = (c.pr.dist * c.pr.dist) / (2 * cfg.sigmaZ * cfg.sigmaZ) + log(max(cfg.sigmaZ, 1e-3));
          // light heading gate
          if (fx.heading != null && c.pr.edgeHeadingDeg != null) {
            final dh = _angleDiffDeg(fx.heading!, c.pr.edgeHeadingDeg!);
            if (dh > 100) c.cost += 2.0;
          }
        }
        trellis.add(top);
      }
    }

    for (var i = 1; i < trellis.length; i++) {
      final prev = trellis[i - 1], curr = trellis[i];
      for (var j = 0; j < curr.length; j++) {
        var best = double.infinity;
        int? arg;
        for (var k = 0; k < prev.length; k++) {
          final trans = _transition(prev[k].pr, curr[j].pr, stepGC[i - 1]);
          final tot = prev[k].cost + trans + curr[j].cost;
          if (tot < best) {
            best = tot;
            arg = k;
          }
        }
        curr[j].cost = best;
        curr[j].prev = arg;
      }
    }

    // backtrack
    var last = trellis.last, idx = 0, best = last[0].cost;
    for (var j = 1; j < last.length; j++) {
      if (last[j].cost < best) {
        best = last[j].cost;
        idx = j;
      }
    }

    final snapped = <LatLng>[], edges = <int?>[];
    var conf = 0.0;
    for (int i = trellis.length - 1; i >= 0; i--) {
      final c = trellis[i][idx];
      snapped.insert(0, c.pr.snapped);
      edges.insert(0, c.pr.edgeId >= 0 ? c.pr.edgeId : null);
      conf += exp(-c.pr.dist / max(cfg.sigmaZ, 1));
      idx = c.prev ?? 0;
    }
    return MatchResult(snapped, edges, conf / snapped.length, false);
  }

  double _transition(_Proj a, _Proj b, double gcDist) {
    if (a.isNull || b.isNull) return 0.2 * gcDist / max(cfg.beta, 1);
    final route = _routeDistanceBetween(a, b, graph, cfg.dijkstraCapMeters);
    final d = route.isFinite ? (route - gcDist).abs() : gcDist + 80;
    return d / max(cfg.beta, 1); // −log of Exp(d|β) up to a constant
  }
}

/// ===== Projections & candidates =====
class _Cand {
  final _Proj pr;
  double cost = 0;
  int? prev;
  _Cand(this.pr);
}

class _Proj {
  final int edgeId;
  final LatLng snapped;
  final double dist;
  final double off;
  final double edgeLen;
  final int u, v;
  final bool isNull;
  final double? edgeHeadingDeg;
  _Proj(this.edgeId, this.snapped, this.dist, this.off, this.edgeLen, this.u, this.v, {this.edgeHeadingDeg, this.isNull = false});
  _Proj.nullProj(LatLng p) : edgeId = -1, snapped = p, dist = 0, off = 0, edgeLen = 1, u = -1, v = -1, isNull = true, edgeHeadingDeg = null;
}

_Proj _projectToEdge(LatLng p, RoadEdge e) {
  var bestD = double.infinity, bestOff = 0.0, bestPt = e.shape.first;
  var cum = 0.0;
  final head = _bearingDeg(e.shape.first, e.shape.last);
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
  return _Proj(e.id, bestPt, bestD, bestOff, e.length, e.u, e.v, edgeHeadingDeg: head);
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

/// ===== Routing distance between projections via endpoints (tiny Dijkstra) =====
double _routeDistanceBetween(_Proj a, _Proj b, RoadGraph g, double cap) {
  final fromAtoU = a.off, fromAtoV = a.edgeLen - a.off;
  final toBfromU = b.off, toBfromV = b.edgeLen - b.off;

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

/// ===== RoadGraph builder (merge endpoints within epsilon) =====
class RoadGraphBuilder {
  final double snapMeters;
  RoadGraphBuilder({this.snapMeters = 3.0});
  RoadGraph build(List<List<LatLng>> polylines, {List<bool>? oneways, List<int>? priorities}) {
    final nodes = <int, RoadNode>{};
    final ndx = <String, int>{};
    int nextNode = 1;
    int nodeIdFor(LatLng p) {
      final key = _nodeKey(p, snapMeters);
      return ndx.putIfAbsent(key, () {
        nodes[nextNode] = RoadNode(nextNode, p);
        return nextNode++;
      });
    }

    final edges = <RoadEdge>[];
    for (var i = 0; i < polylines.length; i++) {
      final shape = polylines[i];
      if (shape.length < 2) continue;
      final u = nodeIdFor(shape.first), v = nodeIdFor(shape.last);
      final e = RoadEdge(edges.length + 1, u, v, shape, oneway: oneways != null ? oneways[i] : false, priority: priorities != null ? max(1, priorities[i]) : 1);
      edges.add(e);
    }
    return RoadGraph(nodes, edges);
  }

  static String _nodeKey(LatLng p, double epsM) {
    final dLat = epsM / _my(), dLng = epsM / _mx(p.lat);
    final i = (p.lat / dLat).round();
    final j = (p.lng / dLng).round();
    return '$i:$j';
  }
}

/// ===== Geometry & helpers =====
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

double _angleDiffDeg(double a, double b) {
  var d = (a - b) % 360.0;
  if (d < -180) d += 360;
  if (d > 180) d -= 360;
  return d.abs();
}

double _toRad(double d) => d * pi / 180.0;
double _toDeg(double r) => r * 180.0 / pi;
// meters per degree approximations
double _mx(double lat) => 111320.0 * cos(_toRad(lat)).abs().clamp(0.01, 1.0);
double _my() => 111320.0;
double _dx(LatLng a, LatLng b) => (b.lng - a.lng) * _mx((a.lat + b.lat) / 2);
double _dy(LatLng a, LatLng b, {required double refLat}) => (b.lat - a.lat) * _my();

double _polyLen(List<LatLng> s) {
  var L = 0.0;
  for (var i = 1; i < s.length; i++) L += _haversine(s[i - 1], s[i]);
  return L;
}

class _NearestOnLine {
  final LatLng point, segA, segB;
  const _NearestOnLine(this.point, this.segA, this.segB);
}

_NearestOnLine _nearestOnPolyline(LatLng p, List<LatLng> line) {
  var best = double.infinity;
  late LatLng bestPt;
  late LatLng bestA, bestB;
  for (var i = 1; i < line.length; i++) {
    final a = line[i - 1], b = line[i];
    final pr = _projectPointToSegment(p, a, b);
    final d = _haversine(p, pr.snapped);
    if (d < best) {
      best = d;
      bestPt = pr.snapped;
      bestA = a;
      bestB = b;
    }
  }
  return _NearestOnLine(bestPt, bestA, bestB);
}
