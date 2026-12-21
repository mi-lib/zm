/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_array - vector array class.
 */

#include <zm/zm_vec.h>

/* allocate a vector array. */
bool zVecArrayAlloc(zVecArray *array, int dim, int num)
{
  int i;

  zArrayAlloc( array, zVec, num );
  if( zArraySize(array) < num ) return false; /* failed to allocate the array */
  for( i=0; i<num; i++ )
    if( !( *zArrayElemNC(array,i) = zVecAlloc( dim ) ) ){
      ZALLOCERROR();
      zVecArrayFree( array );
      return false;
    }
  return true;
}

/* free vector array. */
void zVecArrayFree(zVecArray *array)
{
  int i;

  if( zArrayIsAllocated( array ) ) /* vectors referred to are not freed */
    for( i=0; i<zArrayCapacity(array); i++ )
      zVecFree( *zArrayElemNC(array,i) );
  zArrayFree( array );
}

/* fill the array with the same vector. */
zVec zVecArrayFill(zVecArray *array, zVec v)
{
  int i;

  for( i=0; i<zArraySize(array); i++ )
    if( !zVecSizeEqual( *zArrayElemNC(array,i), v ) ){
      ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
      return NULL;
    }
  for( i=0; i<zArraySize(array); i++ )
    zVecCopyNC( v, *zArrayElemNC(array,i) );
  return v;
}
