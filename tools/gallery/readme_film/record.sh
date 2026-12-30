#!/bin/bash
# records both films of the README on this machine: ./tools/gallery/readme_film/record.sh. Needs Chrome, node, ffmpeg and a C++ compiler; playwright-core is put into build/
# OUT: where the films go (docs/media). The times that were measured go beside them, as films.json
set -e; cd "$(dirname "$0")/../../.."; B=build/readme_film; OUT=${OUT:-docs/media}; mkdir -p $B/emscripten "$OUT"
for t in node npm ffmpeg; do command -v $t > /dev/null || { echo "$t is not installed"; exit 1; }; done
printf '#define EMSCRIPTEN_KEEPALIVE\n' > $B/emscripten/emscripten.h
if [ ! -x $B/host ] || [ -n "$(find include bindings/cad/geonel_app.cpp tools/gallery/readme_film/host.cpp -newer $B/host | head -1)" ]; then echo "building the kernel (some minutes)"; ${CXX:-c++} -std=c++17 -O3 -DNDEBUG -w -I$B -Iinclude -Iinclude -o $B/host tools/gallery/readme_film/host.cpp -pthread; fi
if [ -z "$PLAYWRIGHT" ]; then [ -d $B/npm/node_modules/playwright-core ] || npm install --silent --no-audit --no-fund --prefix $B/npm playwright-core; export PLAYWRIGHT="$PWD/$B/npm/node_modules/playwright-core"; fi
node tools/gallery/readme_film/one_part.mjs "$OUT/fillet-boolean.gif"; node tools/gallery/readme_film/many_parts.mjs "$OUT/many-parts.gif"
node -e 'const fs = require("fs"), os = require("os"), r = (n) => JSON.parse(fs.readFileSync(`build/readme_film/${n}.json`)); fs.writeFileSync(process.argv[1] + "/films.json", JSON.stringify({ cpu: os.cpus()[0].model, cores: os.cpus().length, version: process.argv[2], one: r("one"), many: r("many") }, null, 1) + "\n"); if (r("one").slow) console.log("NOTE: some solves took longer than they are shown (other work on the machine?). Please run it again when the machine is idle.");' "$OUT" "$(git rev-parse --short HEAD)"
node tools/gallery/readme_film/env.mjs "$OUT/films.json"
ls -l "$OUT"/fillet-boolean.gif "$OUT"/many-parts.gif "$OUT"/films.json
