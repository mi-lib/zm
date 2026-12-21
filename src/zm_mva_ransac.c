/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mva_ransac - multivariate analysis analysis: random sample consensus.
 */

#include <zm/zm_mva.h>

/* make an array of pointers to samples. */
static zVec *_zRANSACSampleAddr(zVecData *sample)
{
  zVec *addr, v;
  int i = 0;

  if( !( addr = zAlloc( zVec, zVecDataSize(sample) ) ) ) return NULL;
  zVecDataRewind( sample );
  while( ( v = zVecDataFetch( sample ) ) ) addr[i++] = v;
  return addr;
}

/* randomly select n samples, which are moved to the head of an array of pointers to samples. */
static void _zRANSACSelectRandom(zVec *addr, int size, int n)
{
  zVec tmp;
  int i, j;

  for( i=0; i<n; i++ ){
    j = zRandI( i, size-1 );
    tmp = addr[i]; addr[i] = addr[j]; addr[j] = tmp;
  }
}

/* count number of inliers with respect to a guess. */
static int _zRANSACCountInlier(zVec q, zVec *addr, int size, double (* error_fp)(const zVec,const zVec,void*), void *util, double th)
{
  int i, count = 0;

  for( i=0; i<size; i++ )
    if( fabs( error_fp( q, addr[i], util ) ) < th ) count++;
  return count;
}

/* select inliers, which are moved to the head of an array of pointers to samples. */
static int _zRANSACSelectInlier(zVec q, zVec *addr, int size, double (* error_fp)(const zVec,const zVec,void*), void *util, double th)
{
  zVec tmp;
  int i, count = 0;

  for( i=0; i<size; i++ )
    if( fabs( error_fp( q, addr[i], util ) ) < th ){
      tmp = addr[count]; addr[count++] = addr[i]; addr[i] = tmp;
    }
  return count;
}

/* fit a model to the first n samples of an array of pointers to samples. */
static zVec _zRANSACFit(zVec q, zVec *addr, int n, zVec (* fit_fp)(zVec,zVecData*,void*), void *util)
{
  zVecArray array;
  zVecData selected;

  zArrayInit( &array );
  zArrayAssign( &array, n, addr );
  zVecDataAssignArray( &selected, &array );
  return fit_fp( q, &selected, util );
}

/* RANSAC, where inliers are added to a set if it is not the null pointer. */
static zVec _zRANSAC(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th, zVecData *inlier)
{
  zVec qt, *addr;
  int size, i, count, count_prev = 0;

  if( ( size = zVecDataSize(sample) ) < ns ){
    ZRUNERROR( ZM_ERR_INVALID_NUMSAMP, ns, size );
    return NULL;
  }
  if( ns < zVecSizeNC(q) )
    ZRUNWARN( ZM_WARN_INSUFFICIENT_SAMPLES, ns, zVecSizeNC(q) );
  qt = zVecAlloc( zVecSizeNC(q) );
  addr = _zRANSACSampleAddr( sample );
  if( !qt || !addr ){
    q = NULL;
    goto TERMINATE;
  }
  /* find a candidate of the most likely model */
  while( --nt >= 0 ){
    _zRANSACSelectRandom( addr, size, ns );
    _zRANSACFit( qt, addr, ns, fit_fp, util );
    if( ( count = _zRANSACCountInlier( qt, addr, size, error_fp, util, th ) ) > count_prev ){
      count_prev = count;
      zVecCopyNC( qt, q );
    }
  }
  /* refine the model with the doubled threshold */
  count = _zRANSACSelectInlier( q, addr, size, error_fp, util, th*2 );
  _zRANSACFit( q, addr, count, fit_fp, util );
  if( inlier )
    for( i=0; i<count; i++ )
      if( !zVecDataAdd( inlier, addr[i] ) ){
        q = NULL;
        break;
      }
 TERMINATE:
  zVecFree( qt );
  zFree( addr );
  return q;
}

/* apply RANSAC and save inliers. */
zVec zRANSACSaveInlier(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th, zVecData *inlier)
{
  return _zRANSAC( q, sample, fit_fp, error_fp, util, ns, nt, th, inlier );
}

/* apply RANSAC. */
zVec zRANSAC(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th)
{
  return _zRANSAC( q, sample, fit_fp, error_fp, util, ns, nt, th, NULL );
}

#define ZM_RANSAC_SAMPLE_MIN_RATE 5
#define ZM_RANSAC_SAMPLE_MAX_RATE 0.5
#define ZM_RANSAC_TRIAL_RATE      3
#define ZM_RANSAC_THRESHOLD_RATE  0.1

/* compute selection number from the size of parameters and the number of samples. */
static int _zRANSACAutoSelectionNumber(const zVec q, zVecData *sample, double rate)
{
  return zMin( zVecSizeNC(q)*ZM_RANSAC_SAMPLE_MIN_RATE, zVecDataSize(sample)*(1-rate)*ZM_RANSAC_SAMPLE_MAX_RATE );
}

/* RANSAC with an automatic setting of parameters */
zVec zRANSACAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl)
{
  int ns;

  ns = _zRANSACAutoSelectionNumber( q, sample, rate );
  return zRANSAC( q, sample, fit_fp, error_fp, util,
    ns, ns*ZM_RANSAC_TRIAL_RATE, ZM_RANSAC_THRESHOLD_RATE*nl );
}

/* RANSAC with an automatic setting of parameters */
zVec zRANSACSaveInlierAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl, zVecData *inlier)
{
  int ns;

  ns = _zRANSACAutoSelectionNumber( q, sample, rate );
  return zRANSACSaveInlier( q, sample, fit_fp, error_fp, util,
    ns, ns*ZM_RANSAC_TRIAL_RATE, ZM_RANSAC_THRESHOLD_RATE*nl, inlier );
}
