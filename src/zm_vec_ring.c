/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec_ring - vector ring class.
 */

#include <zm/zm_vec.h>

/* allocate a vector ring. */
bool zVecRingAlloc(zVecRing *ring, int dim, int num)
{
  int i;

  zRingAlloc( ring, zVec, num );
  if( !zRingBuf(ring) ) return false;
  for( i=0; i<num; i++ )
    if( !( *zRingElem(ring,i) = zVecAlloc( dim ) ) ){
      ZALLOCERROR();
      zVecRingFree( ring );
      return false;
    }
  return true;
}

/* free a vector ring. */
void zVecRingFree(zVecRing *ring)
{
  int i;

  if( zRingBuf(ring) )
    for( i=0; i<zRingSize(ring); i++ )
      zVecFree( *zRingElem(ring,i) );
  zRingFree( ring );
}

/* check if all vectors of a ring have the same size with a vector. */
static bool _zVecRingSizeEqual(const zVecRing *ring, const zVec v)
{
  int i;

  for( i=0; i<zRingSize(ring); i++ )
    if( !zVecSizeEqual( zRingBuf(ring)[i], v ) ){
      ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
      return false;
    }
  return true;
}

/* fill a ring with the same vector. */
zVec zVecRingFill(zVecRing *ring, zVec v)
{
  int i;

  if( !_zVecRingSizeEqual( ring, v ) ) return NULL;
  for( i=0; i<zRingSize(ring); i++ )
    zVecCopyNC( v, zRingBuf(ring)[i] );
  return v;
}

/* concatenate vectors of a ring. */
zVec zVecRingCat(zVec v, const zVec c, const zVecRing *ring)
{
  int i, size;

  if( !_zVecRingSizeEqual( ring, v ) ) return NULL;
  size = zMin( zVecSizeNC(c), zRingSize(ring) );
  for( i=0; i<size; i++ )
    zVecCatNCDRC( v, zVecElemNC(c,i), *zRingElem(ring,i) );
  return v;
}

/* linear sum of vectors of a ring. */
zVec zVecRingLinearSum(zVec v, const zVec c, const zVecRing *ring)
{
  if( !_zVecRingSizeEqual( ring, v ) ) return NULL;
  zVecZero( v );
  return zVecRingCat( v, c, ring );
}
