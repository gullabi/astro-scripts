#!/bin/bash
# Build the ESO FORS pipeline from the unpacked kit fors-kit-5.8.8 (https://www.eso.org/sci/software/pipelines/).
# usage: build_esopipe.sh KIT_DIR PREFIX    then: export ESOPIPE=PREFIX
set -euo pipefail
K=$(realpath "$1"); mkdir -p "$2"; P=$(realpath "$2"); B=$P/src
mkdir -p $B $P; cd $B
export PKG_CONFIG_PATH=$P/lib/pkgconfig:$P/lib64/pkgconfig LD_LIBRARY_PATH=$P/lib:$P/lib64 CPPFLAGS="-I$P/include" LDFLAGS="-L$P/lib -L$P/lib64"
step() { echo "=== $1 $(date -u +%T)"; }
for t in cfitsio-4.6.2.tar.gz wcslib-8.4.tar.bz2 fftw-3.3.10.tar.gz gsl-2.8.tar.gz erfa-2.0.1.tar.gz cpl-7.4.tar.gz esorex-3.13.11.tar.gz fors-5.8.8.tar.gz; do [ -d ${t%.tar.*} ] || tar -xf $K/$t; done
[ -e $P/lib/libcfitsio.so ] || { step cfitsio; cd cfitsio-4.6.2; ./configure --prefix=$P --enable-reentrant >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/libwcs.so ] || { step wcslib; cd wcslib-8.4; ./configure --prefix=$P --without-pgplot --disable-fortran --with-cfitsiolib=$P/lib --with-cfitsioinc=$P/include >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/libfftw3.so ] || { step fftw; cd fftw-3.3.10; ./configure --prefix=$P --enable-shared --disable-static --enable-sse2 >/dev/null; make -j4 >/dev/null; make install >/dev/null
  make distclean >/dev/null; ./configure --prefix=$P --enable-shared --disable-static --enable-single --enable-sse2 >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/libgsl.so ] || { step gsl; cd gsl-2.8; ./configure --prefix=$P >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/liberfa.so ] || { step erfa; cd erfa-2.0.1; ./configure --prefix=$P >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/libcplcore.so ] || { step cpl; cd cpl-7.4; ./configure --prefix=$P --with-cfitsio=$P --with-wcslib=$P --with-fftw=$P --without-system-cext --disable-java >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -x $P/bin/esorex ] || { step esorex; cd esorex-3.13.11; ./configure --prefix=$P --with-cpl=$P --with-cext=$P >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
[ -e $P/lib/libtelluriccorr.so ] || { step telluriccorr; [ -d telluriccorr-4.3.3 ] || tar -xf $K/telluriccorr-4.3.3.tar.gz; cd telluriccorr-4.3.3; ./configure --prefix=$P --with-cpl=$P --with-cext=$P >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
ls $P/lib/esopipes-plugins/fors-* >/dev/null 2>&1 || { step fors; cd fors-5.8.8; ./configure --prefix=$P --with-cpl=$P --with-cext=$P --with-telluriccorr=$P --with-gsl=$P --with-erfa=$P >/dev/null; make -j4 >/dev/null; make install >/dev/null; cd ..; }
step done; $P/bin/esorex --version | head -2
