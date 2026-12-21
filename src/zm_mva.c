/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mva - multivariate analysis analysis.
 */

#include <zm/zm_mva.h>
#include <zm/zm_rand.h>

/* the first vector of a set, which is checked if its size matches that of a vector. */
static zVec _zVecDataFirst(zVecData *data, int size)
{
  zVec v;

  zVecDataRewind( data );
  if( !( v = zVecDataPeek( data ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return NULL;
  }
  if( zVecSizeNC(v) != size ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return NULL;
  }
  return v;
}

/* minimum and maximum of all vectors in a set. */
bool zVecDataMinMax(zVecData *data, zVec min, zVec max)
{
  zVec v;
  int i;

  if( !zVecSizeEqual( min, max ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return false;
  }
  if( !_zVecDataFirst( data, zVecSizeNC(min) ) ) return false;
  zVecSetAll( min, HUGE_VAL );
  zVecSetAll( max,-HUGE_VAL );
  while( ( v = zVecDataFetch( data ) ) ){
    for( i=0; i<zVecSizeNC(min); i++ ){
      if( zVecElemNC(min,i) > zVecElemNC(v,i) )
        zVecSetElemNC( min, i, zVecElemNC(v,i) );
      if( zVecElemNC(max,i) < zVecElemNC(v,i) )
        zVecSetElemNC( max, i, zVecElemNC(v,i) );
    }
  }
  return true;
}

/* sum up all vectors in a set. */
zVec zVecDataSum(zVecData *data, zVec sum)
{
  zVec v;

  zVecZero( sum );
  zVecDataRewind( data );
  while( ( v = zVecDataFetch( data ) ) )
    if( !zVecAddDRC( sum, v ) ) return NULL;
  return sum;
}

/* mean of all vectors in a set. */
zVec zVecDataMean(zVecData *data, zVec mean)
{
  if( !_zVecDataFirst( data, zVecSizeNC(mean) ) ) return NULL;
  zVecDataSum( data, mean );
  return zVecDivDRC( mean, zVecDataSize(data) );
}

/* variance of all vectors in a set. */
double zVecDataVar(zVecData *data, zVec mean)
{
  zVec v;
  double var = 0;

  if( !_zVecDataFirst( data, zVecSizeNC(mean) ) ) return HUGE_VAL;
  while( ( v = zVecDataFetch( data ) ) )
    var += zVecSqrDist( v, mean );
  return var / zVecDataSize(data);
}

/* mean and variance of all vectors in a set. */
double zVecDataMeanVar(zVecData *data, zVec mean)
{
  return zVecDataMean( data, mean ) ? zVecDataVar( data, mean ) : HUGE_VAL;
}

/* variance-covariance matrix of all vectors in a set. */
zMat zVecDataCov(zVecData *data, zVec mean, zMat cov)
{
  zVec v, e;

  if( !_zVecDataFirst( data, zVecSizeNC(mean) ) ) return NULL;
  if( !zMatIsSqr(cov) || zMatRowSizeNC(cov) != zVecSizeNC(mean) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  if( !( e = zVecAlloc( zVecSizeNC(mean) ) ) ) return NULL;
  zMatZero( cov );
  while( ( v = zVecDataFetch( data ) ) ){
    zVecSubNC( v, mean, e );
    zMatAddDyadNC( cov, e, e );
  }
  zVecFree( e );
  return zMatDivDRC( cov, zVecDataSize(data) );
}

/* mean and variance-covariance matrix of all vectors in a set. */
zMat zVecDataMeanCov(zVecData *data, zVec mean, zMat cov)
{
  return zVecDataMean( data, mean ) ? zVecDataCov( data, mean, cov ) : NULL;
}

/* sort scores in descending order with the corresponding columns of the loading matrix. */
static void _zVecDataPCASort(zVec score, zMat loading)
{
  int i, im;

  for( i=0; i<zVecSizeNC(score)-1; i++ ){
    zDataMax( zVecBuf(score)+i, zVecSizeNC(score)-i, &im );
    if( ( im += i ) == i ) continue;
    zVecSwapNC( score, i, im );
    zMatSwapColNC( loading, i, im );
  }
}

/* principal component analysis. */
int zVecDataPCA(zVecData *points, double cr, zVec mean, zVec score, zMat loading)
{
  zMat cov;
  int s, n;
  double score_th, score_sum;

  if( !_zVecDataFirst( points, zVecSizeNC(mean) ) ) return -1;
  s = zVecSizeNC( mean );
  if( !( cov = zMatAllocSqr(s) ) ){
    n = -1;
    goto TERMINATE;
  }
  if( !zVecDataMeanCov( points, mean, cov ) ||
      !zMatSymEigJacobi( cov, score, loading ) ){
    n = -1;
    goto TERMINATE;
  }
  _zVecDataPCASort( score, loading );
  /* the number of principal components, the cumulative contribution ratio of which reaches cr */
  score_th = cr * zVecElemSum( score );
  for( score_sum=0, n=0; n<s && score_sum<score_th; n++ )
    score_sum += zVecElemNC(score,n);

 TERMINATE:
  zMatFree( cov );
  return n;
}

/* add vectors generated from normal distribution to a set. */
int zVecDataAddRandND(zVecData *data, int n, zVec mean, zMat cov)
{
  int i = 0, j;
  zVec v, vo;
  zMat b = NULL;
  zIndex idx = NULL;

  if( !zVecDataOwnsVectors( data ) ){
    ZRUNERROR( ZM_ERR_VEC_DATA_NOT_OWNER );
    return 0;
  }
  if( !zMatIsSqr( cov ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSQR );
    return 0;
  }
  if( !zMatColVecSizeEqual( cov, mean ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return 0;
  }
  vo = zVecAlloc( zVecSizeNC(mean) );
  v = zVecAlloc( zVecSizeNC(mean) );
  if( !vo || !v ) goto TERMINATE;
  /* a degenerated covariance (even the rank of zero) is allowed. */
  if( zMatDecompCholeskyAlloc( cov, &b, &idx ) < 0 ) goto TERMINATE;
  for( i=0; i<n; i++ ){
    for( j=0; j<zVecSizeNC(vo); j++ )
      zVecSetElemNC( vo, j, zRandND0( NULL ) );
    zMulMatVecNC( b, vo, v );
    zVecAddNCDRC( v, mean );
    if( !zVecDataAdd( data, v ) ) break;
  }
 TERMINATE:
  zVecFree( vo );
  zVecFree( v );
  zMatFree( b );
  zIndexFree( idx );
  return i;
}

/* generate a set of vectors from normal distribution. */
int zVecDataGenRandND(zVecData *data, int n, zVec mean, zMat cov)
{
  if( !zVecDataOwnsVectors( data ) ){
    ZRUNERROR( ZM_ERR_VEC_DATA_NOT_OWNER );
    return 0;
  }
  return zVecDataClear( data ) ? zVecDataAddRandND( data, n, mean, cov ) : 0;
}
