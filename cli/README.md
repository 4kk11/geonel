# geonel

B-rep modelling from the command line, STEP in and out: Booleans, splits, fillets and chamfers of the solids of files,
and the commands of a CAD (curves, solids, sweeps, lofts, edits, measures) with `geonel cad`.

```sh
geonel a.step b.step difference out.step        # union, intersection
geonel many union out.step a.step b.step c.step
geonel split out.step a.step --with cutter.step
geonel fillet out.step a.step --radius 1 --all
geonel chamfer out.step a.step --distance 1 --all
geonel edges a.step
```

`geonel cad` takes the commands by their names in Rhino (`geonel cad list` shows them):

```sh
geonel cad Circle --center 0,0,0 --radius 5 -o c.step
geonel cad ExtrudeCrv c.step --height 10 -o out.step
geonel cad Shell --faces out.step@0,0,10 --thickness 1 -o shell.step
geonel cad FilletEdge --edges out.step@5,0,10 --radius 1 -o round.step
geonel cad Volume shell.step --json
geonel cad Sweep1 --help                        # the arguments of a command
```

A shape is a file (`file.step`, or `file.step#2` for its third thing; `.stl` and `.obj` are meshes). A face, an edge or a
place: `file.step/f2`, `file.step/e3`, `file.step@x,y,z`. Lengths are millimetres, angles degrees.

`geonel --help` lists the options; `--json` gives one line of JSON. This is the fast engine: floating point with
tolerances, checked before a result is written. Source: https://github.com/4kk11/geonel

On macOS a downloaded file that is not signed is stopped by the system: `xattr -d com.apple.quarantine geonel`.

License: Apache-2.0.
