# Download GCC source (11+)
wget https://ftp.gnu.org/gnu/gcc/gcc-12.2.0/gcc-12.2.0.tar.gz
tar -xf gcc-12.2.0.tar.gz
cd gcc-12.2.0
./contrib/download_prerequisites
mkdir build && cd build
../configure --prefix=$HOME/gcc-12.2 --enable-languages=c,c++ --disable-multilib
make -j4
make install