#include <zm/zm_vec.h>

#define DIM 3
#define N   5

void assert_vec_array()
{
  zVec v, buf[N];
  bool result = true, result_size = false, result_num = false;

  {
    zVecArray array( DIM, N );
    result = array.size == N && array.capacity == N && zArrayIsAllocated( &array );
    for(int i=0; i<N; i++ )
      if( zVecSizeNC(*array.get(i)) != DIM ) result = false;
    v = zVecCreateList( DIM, 1.0, 2.0, 3.0 );
    result = result && array.fill( v ) == v && zVecMatch( *array[N-1], v );
    zVecFree( v );
    array.resize( 2 ); /* vectors beyond the size are freed by the destructor */
    result = result && array.size == 2;
  }
  zAssert( C++::zVecArray (constructor + fill + destructor), result );

  {
    zVecArray array( DIM, N ), dest;
    for(int i=0; i<N; i++ ) buf[i] = *array.get(i);
    {
      zVecArray ref( N, buf ); /* referred array */
      result = ref.size == N && !zArrayIsAllocated( &ref ) && *ref.get(0) == buf[0];
    } /* vectors are not freed */
    result = result && zVecSizeNC(buf[0]) == DIM;
    dest.alloc( DIM+1, 2 );
    array.moveto( dest ); /* the previous vectors of dest are freed */
    result = result && dest.size == N && array.size == 0 && !array.buf && *dest.get(0) == buf[0];
    zVecArray moved( std::move( dest ) );
    result = result && moved.size == N && dest.size == 0 && *moved.get(N-1) == buf[N-1];
    result = result && moved.alloc( 2, 3 ) && moved.size == 3 && zVecSizeNC(*moved.get(0)) == 2;
    moved.assign( N, buf ); /* buf has been freed, but not referred to */
    moved._free();
    result = result && moved.size == 0 && !moved.buf;
    moved._free();
  }
  zAssert( C++::zVecArray (referred array + moveto + alloc + assign + free), result );

  try{ zVecArray a( 0, N ); } catch( std::invalid_argument & ){ result_size = true; }
  try{ zVecArray a( DIM, -1 ); } catch( std::invalid_argument & ){ result_num = true; }
  zAssert( C++::zVecArray (invalid), result_size && result_num );
}

int main()
{
  assert_vec_array();
  return 0;
}
