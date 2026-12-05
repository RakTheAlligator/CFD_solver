#!/usr/bin/env bash
set -euo pipefail

source "$(dirname -- "${BASH_SOURCE[0]}")/quality-versions.sh"
quality_python_paths

case "${1:-all}" in
    all|build) profile=${1:-all} ;;
    *) printf 'Usage: %s [all|build]\n' "$0" >&2; exit 2 ;;
esac
if (( $# > 1 )); then
    printf 'Usage: %s [all|build]\n' "$0" >&2
    exit 2
fi

mkdir -p -- "$quality_dir/downloads"
work=
trap 'if [[ -n $work ]]; then rm -rf -- "$work"; fi' EXIT

install_archive() {
    local url=$1 checksum=$2 destination=$3 format=$4
    local archive=$quality_dir/downloads/${url##*/}
    if [[ -f $destination/.archive-sha256 ]] &&
        [[ $(<"$destination/.archive-sha256") == "$checksum" ]]; then
        return
    fi
    work=$(mktemp -d -- "$quality_dir/install.XXXXXXXX")
    if ! printf '%s  %s\n' "$checksum" "$archive" | sha256sum --check --status; then
        wget -nv -O "$work/download" "$url"
        printf '%s  %s\n' "$checksum" "$work/download" | sha256sum --check
        mv -f -- "$work/download" "$archive"
    fi
    mkdir -- "$work/unpacked"
    case "$format" in
        tar.gz) tar -xzf "$archive" -C "$work/unpacked" ;;
        nested.tar.gz) tar -xzf "$archive" -C "$work/unpacked" --strip-components=1 ;;
        llvm)
            # The full bundle expands to 12 GB. Keep the executable tools and
            # Clang's builtin headers and compiler-rt resources.
            local prefix=LLVM-$llvm_version-Linux-X64
            tar -I 'zstd --memory=1024MB' -xf "$archive" -C "$work/unpacked" --strip-components=1 \
                "$prefix"/bin/{clang,clang++,clang-"${llvm_version%%.*}",clang-format,clang-tidy,clangd,llvm-symbolizer} \
                "$prefix/lib/clang"
            ;;
        zip) unzip -q "$archive" -d "$work/unpacked" ;;
    esac
    printf '%s\n' "$checksum" > "$work/unpacked/.archive-sha256"
    if [[ -e $destination ]]; then
        mv -- "$destination" "$work/previous"
    fi
    mv -T -- "$work/unpacked" "$destination"
    rm -rf -- "$work"
    work=
}

if [[ $profile == all ]]; then
    install_archive "https://github.com/llvm/llvm-project/releases/download/llvmorg-$llvm_version/LLVM-$llvm_version-Linux-X64.tar.zst" \
        "$llvm_sha" "$llvm_dir" llvm
fi
install_archive "https://github.com/Kitware/CMake/releases/download/v$cmake_version/cmake-$cmake_version-linux-x86_64.tar.gz" \
    "$cmake_sha" "$cmake_dir" nested.tar.gz
install_archive "https://github.com/ninja-build/ninja/releases/download/v$ninja_version/ninja-linux.zip" \
    "$ninja_sha" "$ninja_dir" zip
install_archive "https://github.com/actions/python-versions/releases/download/$python_release/python-$python_version-linux-$ubuntu_version-x64.tar.gz" \
    "$python_sha" "$python_dir" tar.gz

if [[ ! -x $cad_dir/bin/python ]]; then
    LD_LIBRARY_PATH="$python_dir/lib" "$python_dir/bin/python3" -m venv "$cad_dir"
fi
# GitHub's CPython build expects libpython in its hosted tool cache. Keep the
# loader path local to Python and its children, including CMake's CAD adapter.
cat > "$cad_dir/python" <<'PYTHON'
#!/usr/bin/env bash
set -euo pipefail
environment=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
runtime=python-${environment##*/cad-}
export LD_LIBRARY_PATH="${environment%/*}/$runtime/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
exec "$environment/bin/python" "$@"
PYTHON
chmod +x -- "$cad_dir/python"

requirements=$quality_root/tools/requirements-quality.txt
packages_sha=$(cat "$requirements" "$quality_root/tools/requirements-cad.txt" | sha256sum)
if [[ ! -f $cad_dir/.packages-sha256 ]] || [[ $(<"$cad_dir/.packages-sha256") != "$packages_sha" ]]; then
    "$cad_dir/python" -m pip --isolated --disable-pip-version-check install \
        --no-cache-dir --index-url https://pypi.org/simple --only-binary=:all: -r "$requirements"
    "$cad_dir/python" -m pip --isolated --no-cache-dir --disable-pip-version-check check
    printf '%s\n' "$packages_sha" > "$cad_dir/.packages-sha256"
fi
"$cad_dir/python" --version
"$cmake_dir/bin/cmake" --version
"$ninja_dir/ninja" --version
if [[ $profile == all ]]; then
    "$llvm_dir/bin/clang" --version
fi
