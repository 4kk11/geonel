# geonel

Boolean operations, splits, fillets and chamfers for B-rep solids: STEP in, STEP out.

```sh
geonel a.step b.step difference out.step        # union, intersection
geonel many union out.step a.step b.step c.step
geonel split out.step a.step --with cutter.step
geonel fillet out.step a.step --radius 1 --all
geonel chamfer out.step a.step --distance 1 --all
geonel edges a.step
```

`geonel --help` lists the options; `--json` gives one line of JSON. This is the fast engine: floating point with
tolerances, checked before a result is written. Source: https://github.com/4kk11/geonel

On macOS a downloaded file that is not signed is stopped by the system: `xattr -d com.apple.quarantine geonel`.

License: Apache-2.0.
