#!/usr/bin/env bash
set -euo pipefail
umask 022
fail() { echo "MTCFD install: $*" >&2; exit 1; }
[[ $PREFIX == /* && $PREFIX != *[[:space:]:]* ]] || fail "Use an absolute PREFIX without whitespace or colons"
dest=$(realpath -m -- "$PREFIX")
[[ $dest != "$PWD" && $dest != "$PWD/"* ]] || fail "Choose a directory outside the source tree"
[[ ! -e $dest && ! -L $PREFIX ]] || fail "$dest already exists. Choose a new PREFIX."
platform=src/OpenFOAM-10/platforms/linux64GccDPInt32Opt
for file in bin/MTCFD "$platform"/bin/{blockMesh,setFields,decomposePar,reconstructPar}; do
    [[ -x $file ]] || fail "Missing $file. Run make first."
done
parent=$(dirname -- "$dest")
mkdir -p -- "$parent"
stage=$(mktemp -d "$parent/.mtcfd-install.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
tar --exclude='*.o' --exclude='*.dep' --exclude='*/platforms/*/src' \
    --exclude='*/platforms/*/applications' --exclude='*/Make/linux*' \
    -cf - bin lib src scripts case Makefile README.md LICENSE |
    tar --no-same-owner -xf - -C "$stage"
mkdir "$stage/tutorials" "$stage/etc"
install -m 644 "$stage/scripts/bashrc" "$stage/etc/bashrc"
ln -s ../case "$stage/tutorials/case"
chmod -R a+rX,go-w "$stage"
mv -Tn -- "$stage" "$dest"
[[ ! -d $stage ]] || fail "Destination changed during install"
trap - EXIT
echo "Installed MTCFD in $dest"
echo "source $dest/etc/bashrc"
