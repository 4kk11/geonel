# The FAST engine only (include/geonel, namespace geonel) on Windows, macOS, Linux and WebAssembly. How to: docs/USAGE.md,
# section 1; the presets: CMakePresets.json. One command configures, builds and tests:
#
#   cmake --workflow --preset win | mac | linux | wasm
#
# The exact engine (include/geonel/exact), its 40 suites (tests/exact) and everything else stay with the Makefile. Headers
# only, C++17, nothing to download but the compiler.
cmake_minimum_required(VERSION 3.25)
project(geonel LANGUAGES CXX)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
option(GEONEL_EXACT_TEST "also tests_exact, which holds the fast engine against the exact one (compiles its headers)" OFF)

add_library(geonel_engine INTERFACE)
target_include_directories(geonel_engine INTERFACE include)
target_compile_features(geonel_engine INTERFACE cxx_std_17)
# The same arithmetic everywhere: without this a compiler for ARM joins a*b+c into one rounding, the one for x64 does not
target_compile_options(geonel_engine INTERFACE -ffp-contract=off)
if(NOT EMSCRIPTEN)  # (include/geonel/par.hpp; without threads: -DGEONEL_NO_THREADS. WebAssembly: geonel_threads below)
  find_package(Threads REQUIRED)
  target_link_libraries(geonel_engine INTERFACE Threads::Threads)
endif()

# what the programs of this folder add to it
add_library(geonel_program INTERFACE)
target_link_libraries(geonel_program INTERFACE geonel_engine)
target_compile_options(geonel_program INTERFACE -Wall -Wextra $<$<CXX_COMPILER_ID:GNU>:-Wno-misleading-indentation>)  # (several statements stand on one line here: only g++ minds)
set(GEONEL_STACK 8388608)  # 8 MB, what Linux and macOS give
if(EMSCRIPTEN)
  target_compile_options(geonel_program INTERFACE -fwasm-exceptions -msimd128)  # (two numbers at once, as written out in core.hpp: Pack2)
  # (malloc that gives up answers null, so that the engine sees std::bad_alloc)
  target_link_options(geonel_program INTERFACE -fwasm-exceptions -sSTACK_SIZE=${GEONEL_STACK} -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB -sABORTING_MALLOC=0)
elseif(WIN32)
  if(MSVC)
    message(FATAL_ERROR "MSVC has not been tried: use llvm-mingw's clang++ (docs/USAGE.md)")
  endif()
  target_link_options(geonel_program INTERFACE -static -Wl,--stack,${GEONEL_STACK})  # (starts without the DLLs of the compiler)
endif()

function(geonel_console name source)  # a program with a main(); for wasm: <name>.js, run by node, that sees the real files
  add_executable(${name} ${ARGN} ${source})
  target_link_libraries(${name} PRIVATE geonel_program)
  if(EMSCRIPTEN)
    target_link_options(${name} PRIVATE -sNODERAWFS=1 -sENVIRONMENT=node -sEXIT_RUNTIME=1)
  endif()
endfunction()

if(EMSCRIPTEN)
  # WebAssembly with threads (docs/USAGE.md, 1.1): what is built with it needs SharedArrayBuffer. The workers are made before the
  # first call, since one that is made during a call starts only after it; the engine never waits for a thread that has not begun.
  function(geonel_threads name pool)  # pool: how many workers, an expression of JavaScript
    target_sources(${name} PRIVATE bindings/js/mimalloc_new.cpp)
    target_compile_options(${name} PRIVATE -pthread)
    target_link_options(${name} PRIVATE -pthread -sMALLOC=mimalloc -sPTHREAD_POOL_SIZE=${pool} -sPTHREAD_POOL_SIZE_STRICT=2
      -sDEFAULT_PTHREAD_STACK_SIZE=${GEONEL_STACK} -sINITIAL_MEMORY=${GEONEL_THREADS_MEMORY} -Wno-pthreads-mem-growth)
  endfunction()
  set(GEONEL_THREADS_MEMORY 64MB CACHE STRING "memory that the module with threads starts with; it grows to 4 GB")
endif()

enable_testing()
set(suites_surfaces tests_border tests_skin tests_holed tests_coons tests_multi tests_rework tests_cloth tests_match tests_between tests_blendedge tests_deform tests_points tests_ridge tests_ballsheet)  # surfaces through curves, knots
set(suites tests_step tests_boolean tests_split tests_many tests_par tests_mesh tests_sweep tests_wire
  tests_nurbs
  tests_revolve tests_affine tests_place tests_chamfer tests_offset tests_feature tests_corners tests_upto tests_untrim tests_divide tests_push tests_connect tests_offset_vary tests_extend)
if(GEONEL_EXACT_TEST)
  list(APPEND suites tests_exact)
endif()
list(APPEND suites tests_sheetio tests_cap tests_extrude tests_trim tests_sew tests_local tests_region tests_mend tests_refit tests_wire_edit tests_array tests_refit_trim tests_polygon tests_polymesh tests_found)  # open faces
list(APPEND suites tests_wire_cross tests_wire_cells tests_wire_measure tests_wire_extend tests_wire_offset tests_wire_fillet tests_wire_blend tests_wire_conic tests_wire_laid tests_shadow tests_bulge tests_wire_draw tests_slab tests_taper tests_boss tests_unroll tests_uvmap tests_devloft)  # curves
list(APPEND suites tests_meet tests_measure tests_silhouette tests_iso tests_box tests_onface)  # curves on faces, measures
list(APPEND suites tests_twins)  # what the entrance does not measure twice, and that a changed face is measured anew
list(APPEND suites tests_units)  # what is made of a solid in inches is in inches
list(APPEND suites tests_doubled)  # two walls on one another: check has to say so
list(APPEND suites tests_cross)  # edges that cross by little: check has to say so
list(APPEND suites tests_through)  # faces of the two solids that run through one another in the result: the Boolean has to say so (through.hpp)
list(APPEND suites tests_folds)  # foldsBack told by the control points (patches.hpp): the same answer as place by place
list(APPEND suites tests_contacts)  # results that touch themselves, where they are asked for (contact.hpp)
list(APPEND suites tests_ssi)  # where curveSurf may leave out a search (ssi.hpp)
list(APPEND suites tests_half)  # what is drawn of a ball cut through its axis
list(APPEND suites tests_text)  # letters of a font file (TextObject)
list(APPEND suites tests_hidden)  # a drawing with its hidden lines (Make2D)
list(APPEND suites tests_flat)  # a face laid flat (Smash, Squish, SquishBack)
list(APPEND suites tests_fillet tests_fillet_wall tests_vary tests_swallow tests_net)  # edges rounded, with few random ones (make test-fb has them all)
list(APPEND suites tests_chain)  # operations one after another, each step held against referees that are not the engine (tests_chain.hpp, tools/fb/fb_chain.cpp)
list(APPEND suites tests_bool_stress)  # Booleans and cuts on awkward placings (flush, touching, a hair apart, thin, turned)
list(APPEND suites tests_offset_parts)  # offsets and hollowed solids of part-like solids, another way (offset_parts.hpp)
list(APPEND suites tests_offset_mend)  # offsets where a few places come to nothing, against the cells of a grid (offset_mend.hpp)
list(APPEND suites tests_parts)  # solids like real parts made from a seed, with what each face came from (tools/fb/fb_parts.hpp): the referee of what heals
if(NOT EMSCRIPTEN)
  list(APPEND suites tests_flux)  # the independent judge of volumes (tools/fb/flux_judge.hpp) against formulas, and the engine against it
endif()
foreach(s IN LISTS suites suites_surfaces)
  geonel_console(${s} tests/${s}.cpp)
  target_include_directories(${s} PRIVATE tests)
  target_compile_definitions(${s} PRIVATE FB_SAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/samples/geonel")
  add_test(NAME ${s} COMMAND ${s})
  set_tests_properties(${s} PROPERTIES TIMEOUT 1800)
endforeach()
target_compile_definitions(tests_ssi PRIVATE SSI_CASES="${CMAKE_CURRENT_SOURCE_DIR}/tests/ssi_cases")  # the inputs of tests_ssi
target_compile_definitions(tests_fillet PRIVATE FEW=24)
target_compile_definitions(tests_vary PRIVATE FEW=60)

set(S ${CMAKE_CURRENT_SOURCE_DIR}/samples/geonel)
if(EMSCRIPTEN)
  # the engine as a module: build/wasm/geonel.mjs + geonel.wasm; bindings/js/geonel_api.mjs is what a program imports
  add_executable(geonel_module bindings/js/geonel_wasm.cpp bindings/cad/geonel_cad.cpp)
  target_link_libraries(geonel_module PRIVATE geonel_program)
  set_target_properties(geonel_module PROPERTIES OUTPUT_NAME geonel SUFFIX .mjs)
  target_link_options(geonel_module PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=web,worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  # the same with threads: geonel_mt.mjs + geonel_mt.wasm, beside the other; the entrance takes it where it can run (geonelThreads: how many)
  add_executable(geonel_module_mt bindings/js/geonel_wasm.cpp bindings/cad/geonel_cad.cpp)
  target_link_libraries(geonel_module_mt PRIVATE geonel_program)
  # (bindings/cad is a unit of its own in the module of the package: what both units tell by one name, it tells by another)
  foreach(t geonel_module geonel_module_mt)
    target_compile_definitions(${t} PRIVATE GEONEL_CAD_UNIT)
  endforeach()
  geonel_threads(geonel_module_mt "Module['geonelThreads']-1")
  set_target_properties(geonel_module_mt PROPERTIES OUTPUT_NAME geonel_mt SUFFIX .mjs)
  target_link_options(geonel_module_mt PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8,wasmMemory,PThread)
  # the CAD for a browser (app/README.md): the module alone; `cmake --build --preset wasm --target app` puts it into one page
  add_executable(geonel_app bindings/cad/geonel_app.cpp)
  target_link_libraries(geonel_app PRIVATE geonel_program)
  target_link_options(geonel_app PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_NAME=GeonelApp -sENVIRONMENT=web,worker,node -sFILESYSTEM=0 -sSINGLE_FILE=1
    -sSINGLE_FILE_BINARY_ENCODE=0 -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  # the same with the commands by name on top (bindings/cad): app/test.mjs holds the two tables of commands against each other
  add_executable(geonel_cad_test bindings/cad/geonel_cad.cpp)
  target_link_libraries(geonel_cad_test PRIVATE geonel_program)
  target_link_options(geonel_cad_test PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_NAME=GeonelApp -sENVIRONMENT=web,worker,node -sFILESYSTEM=0 -sSINGLE_FILE=1
    -sSINGLE_FILE_BINARY_ENCODE=0 -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  add_test(NAME wasm_cad COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/test.mjs $<TARGET_FILE:geonel_cad_test>)
  add_custom_target(app COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/build.mjs $<TARGET_FILE:geonel_app> ${CMAKE_BINARY_DIR}/geonel-app.html DEPENDS geonel_app VERBATIM)
  add_test(NAME wasm_app COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/test.mjs $<TARGET_FILE:geonel_app>)
  add_test(NAME wasm_chain COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/app/app_chain.mjs $<TARGET_FILE:geonel_app> --light)  # commands one after the other, drawn by lot
  add_test(NAME wasm_app_tilted COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/test.mjs $<TARGET_FILE:geonel_app> tilted)  # everything on a plane that leans
  add_test(NAME wasm_reports COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/app/reports.mjs test $<TARGET_FILE:geonel_app>)  # what went wrong in the app (tests/reports): mended has to hold, not mended yet is told of
  add_test(NAME wasm_reports_tool COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/app/reports_test.mjs $<TARGET_FILE:geonel_app>)
  # the stand-in of the module with threads whose threads stop, grow the memory and use it up when told to
  add_executable(geonel_wasm_stops tests/wasm_stops.cpp)
  target_link_libraries(geonel_wasm_stops PRIVATE geonel_program)
  geonel_threads(geonel_wasm_stops "Module['geonelThreads']-1")
  set_target_properties(geonel_wasm_stops PROPERTIES SUFFIX .mjs)
  target_link_options(geonel_wasm_stops PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8,wasmMemory,PThread)
  # tests_par where there are threads (the suite of the same name above has none here)
  geonel_console(tests_par_mt tests/tests_par.cpp)
  target_include_directories(tests_par_mt PRIVATE tests)
  geonel_threads(tests_par_mt 7)
  add_test(NAME tests_par_mt COMMAND tests_par_mt)
  set_tests_properties(tests_par_mt PROPERTIES TIMEOUT 1800)
  set(W ${CMAKE_CURRENT_SOURCE_DIR}/bindings/js)
  add_test(NAME wasm_module COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test.mjs $<TARGET_FILE:geonel_module> 1)
  add_test(NAME wasm_module_mt COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test.mjs $<TARGET_FILE:geonel_module> 8)
  add_test(NAME wasm_threads COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_threads.mjs $<TARGET_FILE:geonel_module> $<TARGET_FILE:geonel_module_mt> $<TARGET_FILE:geonel_wasm_stops>)
  add_test(NAME wasm_names COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_names.mjs $<TARGET_FILE:geonel_module> 150)  # where the faces of the shapes of g.cad come from
  add_test(NAME wasm_code COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_code.mjs $<TARGET_FILE:geonel_module> 3000)  # models that are texts ("geonel/reader")
  add_test(NAME wasm_edit COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_edit.mjs 6000)  # what the screen writes back into such a text
  add_test(NAME wasm_merge COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_merge.mjs 1500 1 $<TARGET_FILE:geonel_module>)  # two of them put together
  set_tests_properties(wasm_module wasm_module_mt wasm_threads wasm_names wasm_code wasm_edit wasm_merge PROPERTIES TIMEOUT 300)
else()
  # the entrance for a user without the exact engine (the same options, JSON and exit codes)
  find_package(Threads REQUIRED)
  geonel_console(geonel cli/geonel.cpp)
  target_sources(geonel PRIVATE bindings/cad/geonel_cad.cpp)  # (geonel cad)
  target_compile_definitions(geonel PRIVATE GEONEL_FAST_ONLY GEONEL_CAD_UNIT)
  target_link_libraries(geonel PRIVATE Threads::Threads)
  function(geonel_run name expect)
    add_test(NAME ${name} COMMAND geonel ${ARGN})
    set_tests_properties(${name} PROPERTIES PASS_REGULAR_EXPRESSION "${expect}")
  endfunction()
  # a box of 10 mm and a ball of radius 3 that sticks out of it: the volume of docs/USAGE.md
  geonel_run(cli_difference "solved .difference.: 8 faces, volume 916.224196" ${S}/rhino8_box_mm.step ${S}/rhino8_ball_mm.step difference cli_d.step --force)
  geonel_run(cli_many "solved .union.: 1 solid.s., " many union cli_m.step ${S}/rhino8_box_mm.step ${S}/rhino8_ball_mm.step --force)
  geonel_run(cli_split "solved .split.: 2 solid.s., " split cli_s.step ${S}/rhino8_cut_box.step --with ${S}/rhino8_cut_plane.step --force)
  # every header by itself, all together, in two files of one program; nothing from outside but the standard library
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_FOUND AND NOT MSVC)
    add_test(NAME headers COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/headers.py --cxx ${CMAKE_CXX_COMPILER})
    set_tests_properties(headers PROPERTIES TIMEOUT 900)
    if(APPLE AND CMAKE_OSX_SYSROOT)  # the compiler inside Xcode finds no standard library by itself: the SDK that everything else here is built with
      set_tests_properties(headers PROPERTIES ENVIRONMENT "SDKROOT=${CMAKE_OSX_SYSROOT}")
    endif()
  endif()
  # the same ball from a file in metres: taken into the unit of the first file
  # geonel cad: a curve made, extruded, and the solid hollowed
  geonel_run(cli_cad_circle "cad|Circle: solved, 1 shape.s. written" cad Circle --radius 5 -o cli_c.step --force)
  geonel_run(cli_cad_extrude "solid, volume 785.398163" cad ExtrudeCrv cli_c.step --height 10 -o cli_e.step --force)
  geonel_run(cli_cad_volume "\"volume\":785.398163" cad Volume cli_e.step)
  geonel_run(cli_cad_shell "solid, volume " cad Shell --faces cli_e.step@0,0,10 --thickness 1 -o cli_s2.step --force)
  set_tests_properties(cli_cad_extrude PROPERTIES DEPENDS cli_cad_circle)
  set_tests_properties(cli_cad_volume cli_cad_shell PROPERTIES DEPENDS cli_cad_extrude)
  geonel_run(cli_units "solved .union.: 8 faces, volume 1029.32153" ${S}/rhino8_box_mm.step ${S}/rhino8_ball_m.step union cli_u.step --force)
endif()

# the programs that measure on the corpus (tools/fb/fb_port_compare.py): cmake --build --preset <p> --target corpus
find_package(Threads)
foreach(t fb_all_step fb_split_step)
  geonel_console(${t} tools/fb/${t}.cpp EXCLUDE_FROM_ALL)
  if(NOT EMSCRIPTEN)
    target_link_libraries(${t} PRIVATE Threads::Threads)
  endif()
endforeach()
add_custom_target(corpus DEPENDS fb_all_step fb_split_step)
