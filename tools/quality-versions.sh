# Official release assets for Ubuntu x86_64.
llvm_version=23.1.7
llvm_sha=bfee2ae6c504a25959214f4af7bfaa7e29b4aaef54f98f59daa3385449c5baf0
cmake_version=4.5.1
cmake_sha=83b71181fb62b4fe8f26067a9321448572e7a43bd04ff6c7f54a24c33698f16d
ninja_version=1.13.2
ninja_sha=5749cbc4e668273514150a80e387a957f933c6ed3f5f11e03fb30955e2bbead6
python_release=3.15.2-40340363276
python_version=${python_release%%-*}
python_ubuntu_24_sha=a945ca657bf4efeac7483c0c82381448d3b651a8d0e49be421c71fd53085cd01
python_ubuntu_26_sha=2c5bc8461e5c9537914c7b6b2fb212c733f2a6f3e20045763538e5d9ac99f43e

quality_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
quality_dir=$quality_root/.quality-tools
llvm_dir=$quality_dir/llvm-$llvm_version
cmake_dir=$quality_dir/cmake-$cmake_version
ninja_dir=$quality_dir/ninja-$ninja_version

quality_python_paths() {
    local ID VERSION_ID
    source /etc/os-release
    ubuntu_version=$VERSION_ID
    case "$ID:$ubuntu_version:$(uname -m)" in
        ubuntu:24.04:x86_64) python_sha=$python_ubuntu_24_sha ;;
        ubuntu:26.04:x86_64) python_sha=$python_ubuntu_26_sha ;;
        *)
            printf 'Pinned quality tools support Ubuntu 24.04 and 26.04 on x86_64.\n' >&2
            return 1
            ;;
    esac
    python_dir=$quality_dir/python-$python_version-$ubuntu_version
    cad_dir=$quality_dir/cad-$python_version-$ubuntu_version
}
