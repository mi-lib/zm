#include <zm/zm_vec.h>

#define DIM 3
#define N   5

void assert_vec_array(void)
{
  zVecArray array, ref;
  zVec v, buf[N];
  int i;
  bool result;

  result = zVecArrayAlloc( &array, DIM, N ) && zArraySize(&array) == N && zArrayCapacity(&array) == N;
  for( i=0; i<N; i++ )
    if( zVecSizeNC(*zArrayElem(&array,i)) != DIM ) result = false;
  zAssert( zVecArrayAlloc, result );

  v = zVecCreateList( DIM, 1.0, 2.0, 3.0 );
  result = zVecArrayFill( &array, v ) == v;
  for( i=0; i<N; i++ )
    if( !zVecMatch( *zArrayElem(&array,i), v ) ) result = false;
  zVecFree( v );
  v = zVecAlloc( DIM+1 );
  zEchoOff();
  result = result && !zVecArrayFill( &array, v );
  zEchoOn();
  zVecFree( v );
  zAssert( zVecArrayFill, result );

  /* referred array */
  for( i=0; i<N; i++ ) buf[i] = *zArrayElem(&array,i);
  zArrayAssign( &ref, N, buf );
  zVecArrayFree( &ref ); /* vectors are not freed */
  result = zArraySize(&ref) == 0 && !zArrayBuf(&ref);
  for( i=0; i<N; i++ )
    if( *zArrayElem(&array,i) != buf[i] || zVecSizeNC(buf[i]) != DIM ) result = false;
  /* vectors beyond the size are also freed (checked by a leak detector) */
  zArraySetSize( &array, 2 );
  zVecArrayFree( &array );
  result = result && zArraySize(&array) == 0 && zArrayCapacity(&array) == 0 && !zArrayBuf(&array);
  zVecArrayFree( &array ); /* twice */
  zAssert( zVecArrayFree, result );
}

int main(void)
{
  assert_vec_array();
  return EXIT_SUCCESS;
}
