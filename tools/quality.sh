#!/usr/bin/env bash
set -euo pipefail

source "$(dirname -- "${BASH_SOURCE[0]}")/quality-versions.sh"
cd -- "$quality_root"

usage() {
    printf 'Usage: %s <format|format-fix|tidy|python|test-debug|test-release|sanitize|sanitize-gcc|clangd>\n' "$0" >&2
    exit 2
}

require_tool() {
    if [[ ! -x $1 ]]; then
        printf 'Missing %s. Run bash tools/install-quality-tools.sh first.\n' "$1" >&2
        exit 1
    fi
}

command=${1:-}
case "$command" in
    clangd)
        shift
        require_tool "$llvm_dir/bin/clangd"
        exec "$llvm_dir/bin/clangd" "$@"
        ;;
    format|format-fix)
        (( $# == 1 )) || usage
        formatter=$llvm_dir/bin/clang-format
        require_tool "$formatter"
        "$formatter" --version
        if [[ $command == format ]]; then
            flags=(--dry-run --Werror)
        else
            flags=(-i)
        fi
        find include src tests verification -type f \( -name '*.hpp' -o -name '*.cpp' \) -print0 \
            | xargs -0r "$formatter" "${flags[@]}"
        exit
        ;;
    tidy|python|test-debug|test-release|sanitize|sanitize-gcc)
        (( $# == 1 )) || usage
        ;;
    *) usage ;;
esac

quality_python_paths
python=$cad_dir/python
require_tool "$python"
helper=$quality_root/tools/check-quality.py
if [[ $command == python ]]; then
    exec "$python" "$helper" python
fi

cmake=$cmake_dir/bin/cmake
ctest=$cmake_dir/bin/ctest
ninja=$ninja_dir/ninja
require_tool "$cmake"
require_tool "$ninja"
compiler=$(command -v g++)
config=Debug
build=$quality_dir/build/gcc-debug
flags=()
case "$command" in
    test-release)
        config=Release
        build=$quality_dir/build/gcc-release
        ;;
    sanitize|sanitize-gcc)
        if [[ $command == sanitize ]]; then
            compiler=$llvm_dir/bin/clang++
            require_tool "$compiler"
            build=$quality_dir/build/clang-sanitizers
        else
            build=$quality_dir/build/gcc-sanitizers
        fi
        flags+=(
            "-DCMAKE_CXX_FLAGS=-fsanitize=address,undefined -fno-omit-frame-pointer"
            "-DCMAKE_EXE_LINKER_FLAGS=-fsanitize=address,undefined"
        )
        ;;
esac

"$cmake" -S . -B "$build" -G Ninja \
    -DCMAKE_MAKE_PROGRAM="$ninja" \
    -DCMAKE_CXX_COMPILER="$compiler" \
    -DCMAKE_BUILD_TYPE="$config" \
    -DBUILD_TESTING=ON \
    -DBUILD_VERIFICATION=ON \
    -DBUILD_RPA_PARAMETRIC_TESTS=OFF \
    -DPython3_EXECUTABLE="$python" \
    "${flags[@]}"
"$python" "$helper" rpa "$ctest" "$build"

if [[ $command == tidy ]]; then
    tidy=$llvm_dir/bin/clang-tidy
    require_tool "$tidy"
    "$tidy" --version
    exec "$python" "$helper" tidy "$tidy" "$build" "${QUALITY_JOBS:-2}"
fi

"$cmake" --build "$build" --parallel "${QUALITY_JOBS:-2}"
if [[ $command == sanitize || $command == sanitize-gcc ]]; then
    export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1
    export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
fi
if [[ $command == sanitize ]]; then
    export ASAN_SYMBOLIZER_PATH=$llvm_dir/bin/llvm-symbolizer
fi
"$ctest" --test-dir "$build" --no-tests=error --output-on-failure
