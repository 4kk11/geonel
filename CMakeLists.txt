# The FAST engine only (include/ek/fast, namespace fb) on Windows, macOS, Linux and WebAssembly. How to: docs/USAGE.md,
# section 1; the presets: CMakePresets.json. One command configures, builds and tests:
#
#   cmake --workflow --preset win | mac | linux | wasm
#
# The exact engine, its 40 suites and everything else stay with the Makefile. Headers
# only, C++17, nothing to download but the compiler.
cmake_minimum_required(VERSION 3.25)
project(ek_fast LANGUAGES CXX)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
option(EK_EXACT_TEST "also tests_fast_exact, which holds the fast engine against the exact one (compiles its headers)" OFF)

add_library(ek_fast INTERFACE)
target_include_directories(ek_fast INTERFACE include/ek)
target_compile_features(ek_fast INTERFACE cxx_std_17)
# The same arithmetic everywhere: without this a compiler for ARM joins a*b+c into one rounding, the one for x64 does not
target_compile_options(ek_fast INTERFACE -ffp-contract=off)
if(NOT EMSCRIPTEN)  # (include/ek/fast/fb_par.hpp; without threads: -DEK_FB_NO_THREADS. WebAssembly: ek_threads below)
  find_package(Threads REQUIRED)
  target_link_libraries(ek_fast INTERFACE Threads::Threads)
endif()

# what the programs of this folder add to it
add_library(ek_program INTERFACE)
target_link_libraries(ek_program INTERFACE ek_fast)
target_compile_options(ek_program INTERFACE -Wall -Wextra $<$<CXX_COMPILER_ID:GNU>:-Wno-misleading-indentation>)  # (several statements stand on one line here: only g++ minds)
set(EK_STACK 8388608)  # 8 MB, what Linux and macOS give
if(EMSCRIPTEN)
  target_compile_options(ek_program INTERFACE -fwasm-exceptions -msimd128)  # (two numbers at once, as written out in fb.hpp: Pack2)
  # (malloc that gives up answers null, so that the engine sees std::bad_alloc)
  target_link_options(ek_program INTERFACE -fwasm-exceptions -sSTACK_SIZE=${EK_STACK} -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB -sABORTING_MALLOC=0)
elseif(WIN32)
  if(MSVC)
    message(FATAL_ERROR "MSVC has not been tried: use llvm-mingw's clang++ (docs/USAGE.md)")
  endif()
  target_link_options(ek_program INTERFACE -static -Wl,--stack,${EK_STACK})  # (starts without the DLLs of the compiler)
endif()

function(ek_console name source)  # a program with a main(); for wasm: <name>.js, run by node, that sees the real files
  add_executable(${name} ${ARGN} ${source})
  target_link_libraries(${name} PRIVATE ek_program)
  if(EMSCRIPTEN)
    target_link_options(${name} PRIVATE -sNODERAWFS=1 -sENVIRONMENT=node -sEXIT_RUNTIME=1)
  endif()
endfunction()

if(EMSCRIPTEN)
  # WebAssembly with threads (docs/USAGE.md, 1.1): what is built with it needs SharedArrayBuffer. The workers are made before the
  # first call, since one that is made during a call starts only after it; the engine never waits for a thread that has not begun.
  function(ek_threads name pool)  # pool: how many workers, an expression of JavaScript
    target_sources(${name} PRIVATE bindings/js/mimalloc_new.cpp)
    target_compile_options(${name} PRIVATE -pthread)
    target_link_options(${name} PRIVATE -pthread -sMALLOC=mimalloc -sPTHREAD_POOL_SIZE=${pool} -sPTHREAD_POOL_SIZE_STRICT=2
      -sDEFAULT_PTHREAD_STACK_SIZE=${EK_STACK} -sINITIAL_MEMORY=${EK_THREADS_MEMORY} -Wno-pthreads-mem-growth)
  endfunction()
  set(EK_THREADS_MEMORY 64MB CACHE STRING "memory that the module with threads starts with; it grows to 4 GB")
endif()

enable_testing()
set(suites_surfaces tests_fast_border tests_fast_skin tests_fast_holed tests_fast_coons tests_fast_multi tests_fast_rework tests_fast_cloth tests_fast_match tests_fast_between tests_fast_blendedge tests_fast_deform tests_fast_points tests_fast_ridge tests_fast_ballsheet)  # surfaces through curves, knots
set(suites tests_fast_step tests_fast_boolean tests_fast_split tests_fast_many tests_fast_par tests_fast_mesh tests_fast_sweep tests_fast_wire
  tests_fast_nurbs
  tests_fast_revolve tests_fast_affine tests_fast_place tests_fast_chamfer tests_fast_offset tests_fast_feature tests_fast_corners tests_fast_upto tests_fast_untrim tests_fast_divide tests_fast_push tests_fast_connect tests_fast_offset_vary tests_fast_extend)
if(EK_EXACT_TEST)
  list(APPEND suites tests_fast_exact)
endif()
list(APPEND suites tests_fast_sheetio tests_fast_cap tests_fast_extrude tests_fast_trim tests_fast_sew tests_fast_local tests_fast_region tests_fast_mend tests_fast_refit tests_fast_wire_edit tests_fast_array tests_fast_refit_trim tests_fast_polygon tests_fast_polymesh tests_fast_found)  # open faces
list(APPEND suites tests_fast_wire_cross tests_fast_wire_cells tests_fast_wire_measure tests_fast_wire_extend tests_fast_wire_offset tests_fast_wire_fillet tests_fast_wire_blend tests_fast_wire_conic tests_fast_wire_laid tests_fast_shadow tests_fast_bulge tests_fast_wire_draw tests_fast_slab tests_fast_taper tests_fast_boss tests_fast_unroll tests_fast_uvmap tests_fast_devloft)  # curves
list(APPEND suites tests_fast_meet tests_fast_measure tests_fast_silhouette tests_fast_iso tests_fast_box tests_fast_onface)  # curves on faces, measures
list(APPEND suites tests_fast_twins)  # what the entrance does not measure twice, and that a changed face is measured anew
list(APPEND suites tests_fast_units)  # what is made of a solid in inches is in inches
list(APPEND suites tests_fast_doubled)  # two walls on one another: fastCheck has to say so
list(APPEND suites tests_fast_cross)  # edges that cross by little: fastCheck has to say so
list(APPEND suites tests_fast_through)  # faces of the two solids that run through one another in the result: the Boolean has to say so (fb_through.hpp)
list(APPEND suites tests_fast_folds)  # foldsBack told by the control points (fb_patches.hpp): the same answer as place by place
list(APPEND suites tests_fast_contacts)  # results that touch themselves, where they are asked for (fb_contact.hpp)
list(APPEND suites tests_fast_ssi)  # where curveSurf may leave out a search (fb_ssi.hpp)
list(APPEND suites tests_fast_half)  # what is drawn of a ball cut through its axis
list(APPEND suites tests_fast_text)  # letters of a font file (TextObject)
list(APPEND suites tests_fast_hidden)  # a drawing with its hidden lines (Make2D)
list(APPEND suites tests_fast_flat)  # a face laid flat (Smash, Squish, SquishBack)
list(APPEND suites tests_fast_fillet tests_fast_fillet_wall tests_fast_vary tests_fast_swallow tests_fast_net)  # edges rounded, with few random ones (make test-fb has them all)
list(APPEND suites tests_fast_chain)  # operations one after another, each step held against referees that are not the engine (tests_fast_chain.hpp, tools/fb_chain.cpp)
list(APPEND suites tests_fast_bool_stress)  # Booleans and cuts on awkward placings (flush, touching, a hair apart, thin, turned)
list(APPEND suites tests_fast_offset_parts)  # offsets and hollowed solids of part-like solids, another way (fb_offset_parts.hpp)
list(APPEND suites tests_fast_offset_mend)  # offsets where a few places come to nothing, against the cells of a grid (fb_offset_mend.hpp)
list(APPEND suites tests_fast_parts)  # solids like real parts made from a seed, with what each face came from (tools/fb_parts.hpp): the referee of what heals
if(NOT EMSCRIPTEN)
  list(APPEND suites tests_fast_flux)  # the independent judge of volumes (tools/flux_judge.hpp) against formulas, and the engine against it
endif()
foreach(s IN LISTS suites suites_surfaces)
  ek_console(${s} tests/${s}.cpp)
  target_include_directories(${s} PRIVATE tests)
  target_compile_definitions(${s} PRIVATE FB_SAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/samples/geonel")
  add_test(NAME ${s} COMMAND ${s})
  set_tests_properties(${s} PROPERTIES TIMEOUT 1800)
endforeach()
target_compile_definitions(tests_fast_ssi PRIVATE SSI_CASES="${CMAKE_CURRENT_SOURCE_DIR}/tests/ssi_cases")  # the inputs of tests_fast_ssi
target_compile_definitions(tests_fast_fillet PRIVATE FEW=24)
target_compile_definitions(tests_fast_vary PRIVATE FEW=60)

set(S ${CMAKE_CURRENT_SOURCE_DIR}/samples/geonel)
if(EMSCRIPTEN)
  # the engine as a module: build/wasm/ek_fast.mjs + ek_fast.wasm; bindings/js/ek_fast_api.mjs is what a program imports
  add_executable(ek_fast_module bindings/js/ek_fast_wasm.cpp)
  target_link_libraries(ek_fast_module PRIVATE ek_program)
  set_target_properties(ek_fast_module PROPERTIES OUTPUT_NAME ek_fast SUFFIX .mjs)
  target_link_options(ek_fast_module PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=web,worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  # the same with threads: ek_fast_mt.mjs + ek_fast_mt.wasm, beside the other; the entrance takes it where it can run (ekThreads: how many)
  add_executable(ek_fast_module_mt bindings/js/ek_fast_wasm.cpp)
  target_link_libraries(ek_fast_module_mt PRIVATE ek_program)
  ek_threads(ek_fast_module_mt "Module['ekThreads']-1")
  set_target_properties(ek_fast_module_mt PROPERTIES OUTPUT_NAME ek_fast_mt SUFFIX .mjs)
  target_link_options(ek_fast_module_mt PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8,wasmMemory,PThread)
  # the demo for a browser (demo/README.md): the module alone; `cmake --build --preset wasm --target demo` puts it into one page
  add_executable(ek_demo demo/ek_demo.cpp)
  target_link_libraries(ek_demo PRIVATE ek_program)
  target_link_options(ek_demo PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_NAME=EkDemo -sENVIRONMENT=web,worker,node -sFILESYSTEM=0 -sSINGLE_FILE=1
    -sSINGLE_FILE_BINARY_ENCODE=0 -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  add_custom_target(demo COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/demo/build.mjs $<TARGET_FILE:ek_demo> ${CMAKE_BINARY_DIR}/geonel-demo.html DEPENDS ek_demo VERBATIM)
  add_test(NAME wasm_demo COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/demo/test.mjs $<TARGET_FILE:ek_demo>)
  # the CAD for a browser (app/README.md): the module alone; `cmake --build --preset wasm --target app` puts it into one page
  add_executable(ek_app app/ek_app.cpp)
  target_link_libraries(ek_app PRIVATE ek_program)
  target_link_options(ek_app PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_NAME=EkApp -sENVIRONMENT=web,worker,node -sFILESYSTEM=0 -sSINGLE_FILE=1
    -sSINGLE_FILE_BINARY_ENCODE=0 -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8)
  add_custom_target(app COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/build.mjs $<TARGET_FILE:ek_app> ${CMAKE_BINARY_DIR}/geonel-app.html DEPENDS ek_app VERBATIM)
  add_test(NAME wasm_app COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/test.mjs $<TARGET_FILE:ek_app>)
  add_test(NAME wasm_chain COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/app_chain.mjs $<TARGET_FILE:ek_app> --light)  # commands one after the other, drawn by lot
  add_test(NAME wasm_app_tilted COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/app/test.mjs $<TARGET_FILE:ek_app> tilted)  # everything on a plane that leans
  add_test(NAME wasm_reports COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/reports.mjs test $<TARGET_FILE:ek_app>)  # what went wrong in the app (tests/reports): mended has to hold, not mended yet is told of
  add_test(NAME wasm_reports_tool COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${CMAKE_CURRENT_SOURCE_DIR}/tools/reports_test.mjs $<TARGET_FILE:ek_app>)
  # the stand-in of the module with threads whose threads stop, grow the memory and use it up when told to
  add_executable(ek_wasm_stops tests/wasm_stops.cpp)
  target_link_libraries(ek_wasm_stops PRIVATE ek_program)
  ek_threads(ek_wasm_stops "Module['ekThreads']-1")
  set_target_properties(ek_wasm_stops PROPERTIES SUFFIX .mjs)
  target_link_options(ek_wasm_stops PRIVATE --no-entry -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=worker,node -sFILESYSTEM=0
    -sEXPORTED_FUNCTIONS=_malloc,_free -sEXPORTED_RUNTIME_METHODS=HEAPU8,wasmMemory,PThread)
  # tests_fast_par where there are threads (the suite of the same name above has none here)
  ek_console(tests_fast_par_mt tests/tests_fast_par.cpp)
  target_include_directories(tests_fast_par_mt PRIVATE tests)
  ek_threads(tests_fast_par_mt 7)
  add_test(NAME tests_fast_par_mt COMMAND tests_fast_par_mt)
  set_tests_properties(tests_fast_par_mt PROPERTIES TIMEOUT 1800)
  set(W ${CMAKE_CURRENT_SOURCE_DIR}/bindings/js)
  add_test(NAME wasm_module COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test.mjs $<TARGET_FILE:ek_fast_module> 1)
  add_test(NAME wasm_module_mt COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test.mjs $<TARGET_FILE:ek_fast_module> 8)
  add_test(NAME wasm_threads COMMAND ${CMAKE_CROSSCOMPILING_EMULATOR} ${W}/test_threads.mjs $<TARGET_FILE:ek_fast_module> $<TARGET_FILE:ek_fast_module_mt> $<TARGET_FILE:ek_wasm_stops>)
  set_tests_properties(wasm_module wasm_module_mt wasm_threads PROPERTIES TIMEOUT 300)
else()
  # the entrance for a user without the exact engine (the same options, JSON and exit codes)
  find_package(Threads REQUIRED)
  ek_console(geonel tools/geonel.cpp)
  target_compile_definitions(geonel PRIVATE EK_FAST_ONLY)
  target_link_libraries(geonel PRIVATE Threads::Threads)
  function(ek_run name expect)
    add_test(NAME ${name} COMMAND geonel ${ARGN})
    set_tests_properties(${name} PROPERTIES PASS_REGULAR_EXPRESSION "${expect}")
  endfunction()
  # a box of 10 mm and a ball of radius 3 that sticks out of it: the volume of docs/USAGE.md
  ek_run(cli_difference "solved .difference.: 8 faces, volume 916.224196" ${S}/rhino8_box_mm.step ${S}/rhino8_ball_mm.step difference cli_d.step --force)
  ek_run(cli_many "solved .union.: 1 solid.s., " many union cli_m.step ${S}/rhino8_box_mm.step ${S}/rhino8_ball_mm.step --force)
  ek_run(cli_split "solved .split.: 2 solid.s., " split cli_s.step ${S}/rhino8_cut_box.step --with ${S}/rhino8_cut_plane.step --force)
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
  ek_run(cli_units "solved .union.: 8 faces, volume 1029.32153" ${S}/rhino8_box_mm.step ${S}/rhino8_ball_m.step union cli_u.step --force)
endif()

# the programs that measure on the corpus (tools/fb_port_compare.py): cmake --build --preset <p> --target corpus
find_package(Threads)
foreach(t fb_all_step fb_split_step)
  ek_console(${t} tools/${t}.cpp EXCLUDE_FROM_ALL)
  if(NOT EMSCRIPTEN)
    target_link_libraries(${t} PRIVATE Threads::Threads)
  endif()
endforeach()
add_custom_target(corpus DEPENDS fb_all_step fb_split_step)
