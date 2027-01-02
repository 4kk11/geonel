CXX ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Iinclude
PYTHON ?= python3
# Windows (llvm-mingw's clang++; there is no g++): the tools of `parity` and `realcorpus` are linked statically, so that
# they start without the compiler's DLLs (libc++, libunwind) on the PATH of whoever runs them
ifeq ($(OS),Windows_NT)
ifeq ($(origin CXX),default)
CXX := clang++
endif
# the main thread's stack: 8 MB as on Linux and macOS (the Windows default of 1 MB overflows in tests_generic)
STACK_LDFLAGS ?= -Wl,--stack,8388608
TOOL_LDFLAGS ?= -static $(STACK_LDFLAGS)
else
THREADS ?= -pthread
endif
SUITES := tests tests_curved tests_mixed tests_cone tests_generic tests_ops tests_boxes tests_heal tests_step tests_nurbs tests_nurbs_chart tests_nurbs_solid tests_nurbs_cut tests_nurbs_cut2 tests_nurbs_cut3 tests_nurbs_mesh tests_nurbs_point tests_nurbs_sphere tests_nurbs_cylinder tests_nurbs_vertex tests_nurbs_foreign tests_nurbs_section tests_nurbs_brep tests_nurbs_ops tests_nurbs_bool tests_nurbs_ssi tests_nurbs_boolean tests_nurbs_csg tests_patch tests_trimmed tests_cells tests_welded tests_tb tests_tb_boolean tests_tb_step tests_tb_tangent tests_tb_any tests_tb_out tests_scale tests_selfx
BIN := build
# `make test`: the whole run of the fast engine (CMakePresets.json)
ifeq ($(OS),Windows_NT)
PRESET := win
else ifeq ($(shell uname -s),Darwin)
PRESET := mac
else
PRESET := linux
endif

.PHONY: studio-test cli-pack cli-test cli-publish cli-version npm-pack npm-test npm-publish npm-version pypi-pack pypi-test pypi-publish pypi-version tree geonel test-geonel verify-quick verify-full verify-check verify-table realcorpus realcorpus-clean parity parity-clean stepcheck all test test-exact test-exact-par test-exact-fast sanitize-exact status scale gallery gallery-tb gallery-nurbs gallery-freeform gallery-patch fuzz-nurbs fuzz bench clean
all: $(SUITES:%=$(BIN)/%)

# (tests_patch.cpp includes its part on solids of revolution)
$(BIN)/tests_patch: tests/exact/tests_patch_revolved.inc tests/exact/tests_patch_prismpair.inc
$(BIN)/tests_nurbs_ssi: tests/exact/tests_nurbs_ssi_same.inc tests/exact/tests_nurbs_ssi_turn.inc
$(BIN)/tests_tb_tangent: tests/exact/tests_tb_tangent_corner.inc tests/exact/tests_tb_tangent_mitre.inc tests/exact/tests_tb_tangent_skew.inc tests/exact/tests_tb_tangent_hint.inc tests/exact/tests_tb_tangent_ring.inc tests/exact/tests_tb_tangent_join.inc tests/exact/tests_tb_tangent_rail.inc tests/exact/tests_tb_tangent_touchcorner.inc tests/exact/tests_tb_tangent_turn.inc tests/exact/tests_tb_tangent_cusp.inc tests/exact/tests_tb_tangent_dimple.inc tests/exact/tests_tb_dimple.inc tests/exact/tests_tb_flip.inc tests/exact/tests_tb_tangent_sink.inc tests/exact/tests_tb_sink.inc
$(BIN)/tests_tb_step: tests/exact/tests_tb_dimple.inc tests/exact/tests_tb_flip.inc tests/exact/tests_tb_sink.inc
# (tests_tb_out.cpp takes the referee in whole: the text of the tool)
$(BIN)/tests_tb_out: tools/tb/tb_tangent_step.cpp

$(BIN)/%: tests/exact/%.cpp include/geonel/label.hpp include/geonel/exact/*.hpp
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(EXTRA) $(STACK_LDFLAGS) -o $@ $<

# the entrance for a user (docs/USAGE.md): build/geonel (geonel.exe on Windows, linked statically there so that it
# starts without the compiler's DLLs - Rhino calls it). Its suite is NOT in SUITES: it needs the built program beside
# it, and the 40 suites of SUITES are what tools/verify.py counts and has recorded times for. Run it with
# `make test-geonel` (39 s on 2026-12-22, Windows).
geonel: $(BIN)/geonel
$(BIN)/geonel: cli/geonel.cpp cli/cad.hpp bindings/cad/*.cpp bindings/cad/*.hpp include/geonel/exact/*.hpp include/geonel/*.hpp
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(THREADS) $(TOOL_LDFLAGS) -DGEONEL_CAD_UNIT -o $@ $< bindings/cad/geonel_cad.cpp
$(BIN)/tests_geonel: tests/exact/tests_geonel.cpp include/geonel/*.hpp cli/geonel.cpp cli/cad.hpp bindings/cad/*.cpp bindings/cad/*.hpp tools/tb/tb_tool_step.cpp tools/tb/tb_pair_out.cpp tools/tb/tb_bool_step.cpp
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(THREADS) $(TOOL_LDFLAGS) -DGEONEL_CAD_UNIT -o $@ tests/exact/tests_geonel.cpp bindings/cad/geonel_cad.cpp
test-geonel: $(BIN)/geonel $(BIN)/tests_geonel
	cd $(BIN) && ./tests_geonel

# the fast engine (include/geonel: doubles with a tolerance), all of its suites: CMake
test:
	cmake --workflow --preset $(PRESET)

# `make -j5 test-fb` runs eleven of them side by side. (Built into $(BIN)/fb: the exact suites have some of the same names)
FB := tests_step tests_boolean tests_split tests_exact tests_many tests_fillet tests_vary tests_par tests_contacts tests_twins tests_flux
.PHONY: test-fb $(FB:%=run-%)
$(FB:%=$(BIN)/fb/%): $(BIN)/fb/%: tests/%.cpp tests/tests_shapes.hpp tests/fillet_judge.hpp tests/vary_judge.hpp include/geonel/exact/*.hpp include/geonel/*.hpp
	@mkdir -p $(BIN)/fb
	$(CXX) $(CXXFLAGS) $(THREADS) $(STACK_LDFLAGS) -o $@ $<
$(FB:%=run-%): run-%: $(BIN)/fb/%
	cd $(BIN) && ./fb/$*
test-fb: $(FB:%=run-%)

# the exact engine (include/geonel/exact, tests/exact): full run (tests_mixed dominates). Runs every suite, then fails if any suite failed (a suite's exit status, not its last line)
test-exact: all
	@cd $(BIN) && fail=0; for s in $(SUITES); do echo "== $$s"; ./$$s > $$s.log 2>&1; r=$$?; tail -1 $$s.log; \
	  if [ $$r -ne 0 ]; then fail=1; grep -n "FAIL\|EXCEPTION\|ERROR" $$s.log | head -20; fi; done; \
	  if [ $$fail -ne 0 ]; then echo "FAILED: at least one suite failed (logs in $(BIN)/<suite>.log)"; exit 1; fi

# the full run with the suites side by side (tests_cone alone takes several GB): make -j8 all && make test-exact-par P=6
test-exact-par: all
	@cd $(BIN) && for s in $(SUITES); do echo $$s; done | xargs -P $(or $(P),4) -I{} sh -c './{} > {}.log 2>&1; echo "exit={} $$?" >> {}.log'; \
	  fail=0; for s in $(SUITES); do echo "== $$s"; tail -2 $$s.log; grep -q "exit=$$s 0" $$s.log || { fail=1; grep -n "FAIL\|EXCEPTION\|ERROR" $$s.log | head -20; }; done; \
	  if [ $$fail -ne 0 ]; then echo "FAILED: at least one suite failed (logs in $(BIN)/<suite>.log)"; exit 1; fi

# quick run for iteration (about 1.5 minutes)
test-exact-fast:
	@$(MAKE) --no-print-directory BIN=build/exact-fast EXTRA="-DFLUSH_N=6 -DRANDOM_N=4 -DCHAIN_N=2 -DMULTI_N=4 -DSPHERE_N=4 -DAXES_N=3 -DCROSS_N=4 -DEQUAL_N=4 -DSPHCYL_N=3 -DTRIPLE_N=2 -DCONE_N=4 -DCONEPAIR_N=2 -DGENERIC_FAST" test-exact

# AddressSanitizer + UBSan on the reduced run (slow: several minutes)
sanitize-exact:
	@$(MAKE) --no-print-directory BIN=build/san CXXFLAGS="-std=c++17 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined -Iinclude" EXTRA="-DFLUSH_N=3 -DRANDOM_N=2 -DCHAIN_N=1 -DMULTI_N=2 -DSPHERE_N=2 -DAXES_N=2 -DCROSS_N=2 -DEQUAL_N=2 -DSPHCYL_N=2 -DTRIPLE_N=1 -DCONE_N=2 -DCONEPAIR_N=1 -DGENERIC_FAST" test-exact

# the progress pages of dashboard/tree/ from tree.json (dashboard/README.md)
tree:
	$(PYTHON) tools/tree.py

# regenerate dashboard/tests.json from a real run
status:
	$(PYTHON) tools/make_status.py

# recompute the showcase models for the browser viewer (gallery/index.html reads gallery/models.json)
scale:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/scale tools/scale.cpp
	$(BIN)/scale 0 16

gallery:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/gallery tools/gallery/gallery.cpp
	$(BIN)/gallery gallery/models.json

# the models of B-reps of trimmed faces (about 2 minutes to compile, 10 seconds to run; with their STEP files: samples/tb_out)
gallery-tb:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/gallery_tb tools/gallery/gallery_tb.cpp
	$(BIN)/gallery_tb gallery/tb/models.json samples/tb_out

# random pairs of free-form solids against the kernel's own Booleans (about 4 minutes for 40 pairs; SEED and N may be set)
fuzz-nurbs:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_nurbs tools/fuzz/fuzz_nurbs.cpp
	$(BIN)/fuzz_nurbs $(or $(SEED),1) $(or $(N),40)

# recompute the Booleans of free-form solids for their viewer page (gallery/freeform/index.html reads gallery/freeform/models.json; about 1.5 minutes)
gallery-freeform:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/gallery_freeform tools/gallery/gallery_freeform.cpp
	$(BIN)/gallery_freeform gallery/freeform/models.json

# recompute the NURBS examples for their own viewer page (gallery/nurbs/index.html reads gallery/nurbs/models.json; about 2 s)
gallery-nurbs:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/gallery_nurbs tools/gallery/gallery_nurbs.cpp
	$(BIN)/gallery_nurbs gallery/nurbs/models.json

# the examples of Booleans with faces on NURBS patches (gallery/patch/index.html reads gallery/patch/models.json; a few seconds)
gallery-patch:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/gallery_patch tools/gallery/gallery_patch.cpp
	$(BIN)/gallery_patch gallery/patch/models.json

# time a fixed list of representative Booleans (writes dashboard/bench.json; fails when a volume is wrong)
stepcheck:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/stepcheck tools/corpus/stepcheck.cpp

# ほかのカーネル（Rhino 8・OCCT）と、同じ入力・同じ条件で比べて HTML にする（docs/COMPARE.md）
#   make compare            抜き取り   make compare-full EACH=200   種類ごとに 200 組まで（EACH を省くと全件）
.PHONY: compare compare-full test-compare
compare:
	PYTHONUTF8=1 $(PYTHON) tools/compare/compare.py run --set quick $(if $(WAIT),--wait $(WAIT)) $(if $(ID),--id $(ID))

compare-full:
	PYTHONUTF8=1 $(PYTHON) tools/compare/compare.py run --set full $(if $(WAIT),--wait $(WAIT)) $(if $(EACH),--limit-each $(EACH)) $(if $(ID),--id $(ID))

test-compare:
	PYTHONUTF8=1 $(PYTHON) tests/compare/test_compare.py

bench:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/bench tools/bench.cpp
	$(BIN)/bench dashboard/bench.json

# search for failures on random degenerate configurations (2 to 5 s each): make fuzz N=300 SEED=7
fuzz:
	@mkdir -p $(BIN)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_parallel tools/fuzz/fuzz_parallel.cpp
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_spheres tools/fuzz/fuzz_spheres.cpp
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_cross tools/fuzz/fuzz_cross.cpp
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_cone tools/fuzz/fuzz_cone.cpp
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_torus tools/fuzz/fuzz_torus.cpp
	$(BIN)/fuzz_parallel $(or $(N),100) $(or $(SEED),1)
	$(BIN)/fuzz_spheres $(or $(N),100) $(or $(SEED),1)
	$(BIN)/fuzz_cross $(or $(N),100) $(or $(SEED),1)
	$(BIN)/fuzz_cone $(or $(N),100) $(or $(SEED),1)
	$(BIN)/fuzz_torus $(or $(NT),20) $(or $(SEED),1)
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_patch tools/fuzz/fuzz_patch.cpp
	$(BIN)/fuzz_patch $(or $(NP),40) $(or $(SEED),1)
	$(BIN)/fuzz_patch $(or $(NPN),20) $(or $(SEED),1) nn
	$(CXX) $(CXXFLAGS) $(STACK_LDFLAGS) -o $(BIN)/fuzz_flat tools/fuzz/fuzz_flat.cpp
	$(BIN)/fuzz_flat $(or $(NF),100) $(or $(SEED),1)
	$(BIN)/fuzz_flat $(or $(NFS),40) $(or $(SEED),1) 4 slant

# the Rhino comparison corpus v1 (docs/PARITY.md): 334 pairs = 1002 Booleans, here and in Rhino 8, into dashboard/parity.json.
# Needs a running Rhino 8 that answers rhino-cli. P = kernel operations at a time (default 4). About 1 hour.
# The steps keep their records in build/parity/ and skip what is recorded: `make parity-clean` first for a fresh run.
parity:
	@mkdir -p build/parity/corpus
	$(CXX) $(CXXFLAGS) $(TOOL_LDFLAGS) -o build/parity_gen tools/corpus/parity_gen.cpp
	build/parity_gen gen build/parity/corpus > build/parity/gen.log
	$(PYTHON) tools/corpus/parity_run.py manifest --check
	$(PYTHON) tools/corpus/parity_run.py kernel --jobs $(or $(P),4)
	$(PYTHON) tools/corpus/parity_run.py rhino
	$(PYTHON) tools/corpus/parity_run.py merge --jobs $(or $(P),4)

parity-clean:
	rm -f build/parity/kernel.jsonl build/parity/rhino.jsonl build/parity/referee.jsonl

# the real-model corpus v1 (docs/REALCORPUS.md): 538 public STEP files this kernel did not make (ABC Dataset chunk 0000,
# NIST test cases) through reading, a cut by a plane and Booleans with a box, into dashboard/realmodels.json.
# Downloads 1.6 GB into ../corpus-data (REALCORPUS_DATA) on the first run; needs 7z, and a running Rhino 8 that answers
# rhino-cli for the comparison of the volumes. P = kernel steps at a time (default 4). About 35 minutes (kernel 27, Rhino 6).
# The steps keep their records in build/realcorpus/ and skip what is recorded: `make realcorpus-clean` first for a fresh run.
realcorpus:
	@mkdir -p build/realcorpus
	$(CXX) $(CXXFLAGS) $(TOOL_LDFLAGS) -o build/realcorpus_step tools/corpus/realcorpus_step.cpp
	$(PYTHON) tools/corpus/realcorpus_run.py fetch
	$(PYTHON) tools/corpus/realcorpus_run.py select --check
	$(PYTHON) tools/corpus/realcorpus_run.py kernel --jobs $(or $(P),4)
	$(PYTHON) tools/corpus/realcorpus_run.py rhino
	$(PYTHON) tools/corpus/realcorpus_run.py merge

realcorpus-clean:
	rm -f build/realcorpus/kernel.jsonl build/realcorpus/rhino.jsonl build/realcorpus/load_start.txt

# the verification of a candidate version in stages, with a last check that every stage ran (tools/verify.py, docs/WORKFLOW.md):
#   make verify-quick ID=40 SINCE=<git ref of the base version>     every candidate: the suites of the changed headers + samples
#   make verify-full  ID=40 BASE_FILES=../gk-r39/build/realcorpus/tb_out_files     before a version is published: everything
#   make verify-check ID=40                                         only the last check, on build/v40
verify-quick:
	$(PYTHON) tools/verify.py run --id $(ID) --mode quick --since $(SINCE) $(VERIFY_ARGS)

verify-full:
	$(PYTHON) tools/verify.py run --id $(ID) --mode full --base-files $(BASE_FILES) $(VERIFY_ARGS)

verify-check:
	$(PYTHON) tools/verify.py check --id $(ID)

verify-table:
	$(PYTHON) tools/verify.py table

# the npm package `geonel` (bindings/js/; needs Emscripten: python3 tools/setup_emsdk.py, once). To release:
#   make npm-version V=0.1.1   (the number in bindings/js/package.json; commit it)
#   make npm-publish           (builds, tests, publishes; asks for the one-time password, so run it in a terminal)
npm-pack:
	cmake --preset wasm
	cmake --build --preset wasm --target geonel_module geonel_module_mt
	node bindings/js/build.mjs
	cd $(BIN)/npm && npm pack
npm-test: npm-pack
	cmake --build --preset wasm --target geonel_wasm_stops
	cd $(BIN)/wasm && ctest -R 'wasm_module|wasm_threads|wasm_names|wasm_code|wasm_edit|wasm_merge' --output-on-failure
	rm -rf $(BIN)/npm-try && mkdir -p $(BIN)/npm-try && cp bindings/js/smoke.mjs $(BIN)/npm-try/ && echo '{"private":true}' > $(BIN)/npm-try/package.json
	cd $(BIN)/npm-try && npm install --offline --no-audit --no-fund ../npm/geonel-*.tgz && node smoke.mjs
	node bindings/js/test_cad.mjs $(BIN)/npm-try/node_modules/geonel/dist/index.mjs
	node bindings/js/test_run.mjs $(BIN)/npm-try
	node bindings/js/test_studio.mjs $(BIN)/npm-try
	node studio/test.mjs $(BIN)/npm
# the screen of `geonel studio`, pressed in a browser (Playwright: NODE_PATH has to lead to it)
studio-test: npm-pack
	node studio/build.mjs $(BIN)/npm $(BIN)/studio
	node studio/try.mjs $(BIN)/studio
npm-publish: npm-test
	cd $(BIN)/npm && npm publish ./geonel-*.tgz --access public
npm-version:
	@test -n "$(V)" || { echo "make npm-version V=x.y.z"; exit 2; }
	cd bindings/js && npm version $(V) --no-git-tag-version

# the Python package (bindings/python/release.py; PyPI, .github/workflows/pypi.yml). To release:
#   make pypi-version V=0.2.1   (commit and push it)
#   make pypi-publish           (GitHub builds the wheels of all systems; the upload waits for an approval on GitHub)
pypi-pack:
	$(PYTHON) bindings/python/release.py pack
pypi-test:
	$(PYTHON) bindings/python/release.py test
pypi-publish:
	gh workflow run pypi.yml -f to=pypi
pypi-version:
	@test -n "$(V)" || { echo "make pypi-version V=x.y.z"; exit 2; }
	$(PYTHON) bindings/python/release.py version $(V)

# the command `geonel` as a download (cli/release.py; GitHub Releases, .github/workflows/cli.yml). To release:
#   make cli-version V=0.1.1   (commit and push it)
#   make cli-publish           (GitHub builds for all systems and makes a DRAFT release; publish it on GitHub)
cli-pack:
	$(PYTHON) cli/release.py pack
cli-test:
	$(PYTHON) cli/release.py test
cli-publish:
	gh workflow run cli.yml -f release=true
cli-version:
	@test -n "$(V)" || { echo "make cli-version V=x.y.z"; exit 2; }
	$(PYTHON) cli/release.py version $(V)

clean:
	rm -rf build
