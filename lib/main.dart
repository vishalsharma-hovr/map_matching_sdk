import 'package:flutter/material.dart';

import 'map_matching.dart';

void main() {
  runApp(const MyApp());
}

class MyApp extends StatelessWidget {
  const MyApp({super.key});

  // This widget is the root of your application.
  @override
  Widget build(BuildContext context) {
    return MaterialApp(
      title: 'Flutter Demo',
      theme: ThemeData(colorScheme: ColorScheme.fromSeed(seedColor: Colors.deepPurple)),
      home: const MyHomePage(title: 'Flutter Demo Home Page'),
    );
  }
}

class MyHomePage extends StatefulWidget {
  const MyHomePage({super.key, required this.title});

  final String title;

  @override
  State<MyHomePage> createState() => _MyHomePageState();
}

class _MyHomePageState extends State<MyHomePage> {
  int _counter = 0;

  void _incrementCounter() {
    final builder = RoadGraphBuilder(snapMeters: 3);
    final graph = builder.build(
      [
        [LatLng(-33.867342270259947, 151.19433934673535), LatLng(-33.86715521512812, 151.19365801818714)], // edge 1
        // [LatLng(43.6422, -79.3885), LatLng(43.6423, -79.3919)], // edge 2 (one-way)
      ],
      oneways: [false, true],
      priorities: [2, 1],
    );

    // Optional route corridor (prefer real route polyline; here we buffer one):
    final route = RouteConstraint.fromPolylineBuffer(
      [LatLng(-33.867342270259947, 151.19433934673535), LatLng(-33.86715521512812, 151.19365801818714)],
      20, // meters buffer
    );

    final matcher = MapMatcher(
      graph,
      cfg: const MatcherConfig(
        candidateRadiusMeters: 80,
        maxCandidatesPerFix: 8,
        sigmaZ: 8,
        beta: 30,
        dijkstraCapMeters: 800,
        routeSnapMaxDistance: 25,
        gridCellMeters: 180, // spatial index cell ~city block
      ),
    );

    final fixes = <TimedFix>[
      TimedFix(LatLng(-33.86755202446189, 151.19583583702513), 0, heading: 270, speed: 12, accuracy: 6),
      TimedFix(LatLng(-33.86712151878521, 151.19560834274793), 3, heading: 265, speed: 12, accuracy: 6),
      TimedFix(LatLng(-33.8667525121916, 151.19538613903538), 6, heading: 265, speed: 12, accuracy: 6),
      TimedFix(LatLng(-33.86648014915893, 151.19506341459564), 9, heading: 265, speed: 12, accuracy: 6),
      TimedFix(LatLng(-33.866912157607395, 151.19481663609662), 12, heading: 260, speed: 12, accuracy: 6),
      TimedFix(LatLng(-33.86708637536882, 151.19410582240565), 15, heading: 260, speed: 12, accuracy: 6),
    ];

    // AUTO: use route corridor if valid; otherwise HMM
    final res = matcher.match(fixes, mode: MatchMode.auto, route: route);

    // Or force HMM: matcher.match(fixes, mode: MatchMode.hmmOnly);
    for (var u in res.snapped) {
      debugPrint(">>>>>>>> CHECK ${u.lat} ${u.lng}");
    }
    setState(() {
      // Build a tiny local graph (250–300 m radius slice around user)
      // final builder = RoadGraphBuilder();
      // final graph = builder.build([
      //   RawSeg([LatLng(-33.867342270259947, 151.19433934673535), LatLng(-33.867342270259947, 151.19433934673535)], oneway: false, priority: 2),
      //   RawSeg([LatLng(-33.86715521512812, 151.19365801818714), LatLng(-33.8668835056166, 151.1935400009926)], oneway: true, priority: 1),
      //   // ...add a handful more edges here
      // ]);

      // final last5 = <TimedPoint>[
      //   TimedPoint(LatLng(-33.86755202446189, 151.19583583702513), 0, headingDeg: 270, speed: 12),
      //   TimedPoint(LatLng(-33.86712151878521, 151.19560834274793), 3, headingDeg: 265, speed: 12),
      //   TimedPoint(LatLng(-33.8667525121916, 151.19538613903538), 6, headingDeg: 265, speed: 12),
      //   TimedPoint(LatLng(-33.86648014915893, 151.19506341459564), 9, headingDeg: 265, speed: 12),
      //   TimedPoint(LatLng(-33.866912157607395, 151.19481663609662), 12, headingDeg: 265, speed: 12),
      //   // TimedPoint(LatLng(-33.86714626264643, 151.19401203609675), 0, headingDeg: 270, speed: 12),
      //   // TimedPoint(LatLng(-33.867618455580185, 151.19389405263175), 3, headingDeg: 265, speed: 12),
      //   // TimedPoint(LatLng(-33.867794382246416, 151.1939852857017), 6, headingDeg: 265, speed: 12),
      //   // TimedPoint(LatLng(-33.868326711829205, 151.19407112511658), 9, headingDeg: 265, speed: 12),
      //   // TimedPoint(LatLng(-33.86867185786519, 151.19402820104548), 12, headingDeg: 265, speed: 12),
      // ];

      // final matcher = MapMatcher(
      //   graph,
      //   cfg: MatchConfig(candidateRadiusMeters: 80, maxCandidatesPerFix: 8, sigmaZ: 8, beta: 30, dijkstraCapMeters: 800, particles: 150, resampleNeffRatio: 0.6, randomSeed: 42),
      // );

      // // Toggle here:
      // final rHmm = matcher.match(last5, mode: MatchMode.hmm);
      // final rPf = matcher.match(last5, mode: MatchMode.particleFilter);

      // for (var u in rHmm.snapped) {
      //   debugPrint("?>>>>>>>>>> HMM  : ACCURACY : ${rHmm.avgConfidence}:LATLNG ${u.lat},${u.lng}");
      // }
      // for (var u in rPf.snapped) {
      //   debugPrint("?>>>>>>>>>> PARTICLE FILTER : ACCURACY : ${rHmm.avgConfidence} : LAT LNG ${u.lat},${u.lng}");
      // }
      _counter++;
    });
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      appBar: AppBar(backgroundColor: Theme.of(context).colorScheme.inversePrimary, title: Text(widget.title)),
      body: Center(
        child: Column(
          mainAxisAlignment: MainAxisAlignment.center,
          children: <Widget>[
            const Text('You have pushed the button this many times:'),
            Text('$_counter', style: Theme.of(context).textTheme.headlineMedium),
          ],
        ),
      ),
      floatingActionButton: FloatingActionButton(
        onPressed: _incrementCounter,
        tooltip: 'Increment',
        child: const Icon(Icons.add),
      ), // This trailing comma makes auto-formatting nicer for build methods.
    );
  }
}
