/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mva_gmm - multivariate analysis analysis: Gaussian mixture model.
 */

#include <zm/zm_mva.h>

/* ********************************************************** */
/* Gaussian model unit class
 * ********************************************************** */

/* initialize a unit Gaussian model. */
zGMMUnit *zGMMUnitInit(zGMMUnit *gu)
{
  gu->core = NULL;
  gu->cov = NULL;
  gu->weight = HUGE_VAL;
  gu->_cov_inv = NULL;
  gu->_ci_e = NULL;
  gu->_cov_det = HUGE_VAL;
  return gu;
}

/* allocate internal vector for core of a Gaussian model. */
static zGMMUnit *_zGMMUnitCoreAlloc(zGMMUnit *gu, int core_size)
{
  zVecFree( gu->core );
  return ( gu->core = zVecAlloc( core_size ) ) ? gu : NULL;
}

/* allocate internal vectors and matrices for error of a Gaussian model. */
static zGMMUnit *_zGMMUnitErrorAlloc(zGMMUnit *gu, int error_size)
{
  zMatFree( gu->cov );
  zMatFree( gu->_cov_inv );
  zVecFree( gu->_ci_e );
  gu->cov = zMatAllocSqr( error_size );
  gu->_cov_inv = zMatAllocSqr( error_size );
  gu->_ci_e = zVecAlloc( error_size );
  return ( gu->cov && gu->_cov_inv && gu->_ci_e ) ? gu : NULL;
}

/* allocate internal vectors and matrices of a unit Gaussian model. */
zGMMUnit *zGMMUnitAlloc(zGMMUnit *gu, int core_size, int error_size)
{
  if( !_zGMMUnitCoreAlloc( gu, core_size ) ||
      !_zGMMUnitErrorAlloc( gu, error_size ) ) return NULL;
  gu->weight = 0;
  return gu;
}

/* free internal vectors and matrices of a unit Gaussian model. */
void zGMMUnitFree(zGMMUnit *gu)
{
  zVecFree( gu->core );
  zMatFree( gu->cov );
  zMatFree( gu->_cov_inv );
  zVecFree( gu->_ci_e );
}

/* estimate a unit Gaussian model from a cluster of points. */
static void _zGMMUnitEstim(zGMMUnit *gu, zVecData *points, const zVecClusterMethod *method)
{
  zVec p;

  method->core_fp( method, points, method->core_util, gu->core );
  zMatZero( gu->cov );
  zVecDataRewind( points );
  while( ( p = zVecDataFetch( points ) ) ){
    method->error_fp( method, p, gu->core, method->error_util, method->error );
    zMatAddDyadNC( gu->cov, method->error, method->error );
  }
  zMatDivNCDRC( gu->cov, zVecDataSize(points) );
  if( zIsTiny( gu->_cov_det = zMatDet( gu->cov ) ) )
    zMatZero( gu->_cov_inv );
  else
    zMatInv( gu->cov, gu->_cov_inv );
}

/* Gaussian probability density function. */
static double _zGMMUnitPDF(zGMMUnit *gu, const zVec p, const zVecClusterMethod *method)
{
  method->error_fp( method, p, gu->core, method->error_util, method->error );
  zMulMatVec( gu->_cov_inv, method->error, gu->_ci_e );
  return zIsTiny(gu->_cov_det) ? 1.0 :
    exp( -0.5*zVecInnerProd( method->error, gu->_ci_e ) )
      / sqrt( pow(zPIx2,zVecSizeNC(method->error)) * gu->_cov_det );
}

/* a loaded covariance matrix of a Gaussian mixture model. */
static zMat _zGMMUnitLoadedCov(zGMMUnit *gu, zVecData *points, const double load[], double nk, const zVecClusterMethod *method)
{
  zVec p;
  int i = 0;

  zMatZero( gu->cov );
  zVecDataRewind( points );
  while( ( p = zVecDataFetch( points ) ) ){
    method->error_fp( method, p, gu->core, method->error_util, method->error );
    zVecMulNC( method->error, load[i], method->_lerr );
    zMatAddDyadNC( gu->cov, method->_lerr, method->error );
    i++;
  }
  zMatDivDRC( gu->cov, nk );
  zMatInv( gu->cov, gu->_cov_inv );
  gu->_cov_det = zMatDet( gu->cov );
  return gu->cov;
}

/* ********************************************************** */
/* Gaussian mixture model class
 * ********************************************************** */

static zGMM *_zGMMCoreAlloc(zGMM *gmm, int core_size)
{
  zGMMListCell *gc;

  zListForEach( &gmm->glist, gc )
    if( !_zGMMUnitCoreAlloc( &gc->data, core_size ) ) return NULL;
  return gmm;
}

static zGMM *_zGMMErrorAlloc(zGMM *gmm, int error_size)
{
  zGMMListCell *gc;

  zListForEach( &gmm->glist, gc )
    if( !_zGMMUnitErrorAlloc( &gc->data, error_size ) ) return NULL;
  return gmm;
}

/* initialize a Gaussian mixture model. */
zGMM *zGMMInit(zGMM *gmm, int k, int size)
{
  int i;
  zGMMListCell *gc;

  zListInit( &gmm->glist );
  for( i=0; i<k; i++ ){
    if( !( gc = zAlloc( zGMMListCell, 1 ) ) ){
      ZALLOCERROR();
      goto ZGMM_INIT_ERROR;
    }
    zGMMUnitInit( &gc->data );
    if( !zGMMUnitAlloc( &gc->data, size, size ) ){
      ZALLOCERROR();
      free( gc );
      goto ZGMM_INIT_ERROR;
    }
    zListInsertTail( &gmm->glist, gc );
  }
  gmm->log_likelihood = -HUGE_VAL;
  if( !zVecClusterMethodSetDefault( &gmm->method, size ) )
    goto ZGMM_INIT_ERROR;
  return gmm;

 ZGMM_INIT_ERROR:
  zVecClusterMethodInit( &gmm->method );
  zGMMDestroy( gmm );
  return NULL;
}

/* set error function for Gaussian mixture model. */
bool zGMMSetErrorFunc(zGMM *gmm, int error_size, zVec (* error_fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util)
{
  if( !zVecClusterMethodSetErrorFunc( &gmm->method, error_size, error_fp, util ) ) return false;
  return _zGMMErrorAlloc( gmm, error_size ) ? true : false;
}

/* set distance function for Gaussian mixture model. */
bool zGMMSetDistFunc(zGMM *gmm, double (* dist_fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util)
{
  return zVecClusterMethodSetDistFunc( &gmm->method, dist_fp, util ) ? true : false;
}

/* set core function for Gaussian mixture model. */
bool zGMMSetCoreFunc(zGMM *gmm, int core_size, zVec (* core_fp)(const zVecClusterMethod*,zVecData*,void*,zVec), void *util)
{
  if( !zVecClusterMethodSetCoreFunc( &gmm->method, core_size, core_fp, util ) ) return false;
  return _zGMMCoreAlloc( gmm, core_size ) ? true : false;
}

/* set loaded mean function for Gaussian mixture model. */
bool zGMMSetLoadedMeanFunc(zGMM *gmm, zVec (* lm_fp)(const zVecClusterMethod*,zVecData*,const double[],double,void*,zVec), void *util)
{
  return zVecClusterMethodSetLoadedMeanFunc( &gmm->method, lm_fp, util ) ? true : false;
}

/* set functions to cluster data based on the linear-sum for Gaussian mixture model. */
bool zGMMSetMethodLS(zGMM *gmm, void *util)
{
  return zGMMSetErrorFunc( gmm, 1, zVecClusterErrorLS, util ) &&
         zGMMSetCoreFunc( gmm, gmm->method.core_size, zVecClusterCoreLS, util ) &&
         zGMMSetLoadedMeanFunc( gmm, zVecClusterLoadedMeanLS, util );
}

/* destroy a Gaussian mixture model. */
void zGMMDestroy(zGMM *gmm)
{
  zGMMListCell *gc;

  while( !zListIsEmpty( &gmm->glist ) ){
    zListDeleteTail( &gmm->glist, &gc );
    zGMMUnitFree( &gc->data );
    free( gc );
  }
  zVecClusterMethodDestroy( &gmm->method );
}

#ifdef DEBUG
/* print a Gaussian mixture model out to a file. */
static void _zGMMFPrint(FILE *fp, const zGMM *gmm)
{
  zGMMListCell *gc;

  zListForEach( &gmm->glist, gc ){
    zVecFPrint( fp, gc->data.core );
    zMatFPrint( fp, gc->data.cov );
    printf( "%g\n", gc->data.weight );
  }
}
#endif /* DEBUG */

/* expectation phase of EM algorithm to estimate a Gaussian mixture model. */
static bool _zGMMCreateEMExpect(zGMM *gmm, zVecData *points, zMat pdf, zMat load, zVec load_det, zVec nk)
{
  int i, j;
  zGMMListCell *gc;
  zVec v;
  double p, gamma, eps = 0;

  zVecZero( load_det );
  i = 0;
  zVecDataRewind( points );
  while( ( v = zVecDataFetch( points ) ) ){
    j = 0;
    zListForEach( &gmm->glist, gc ){
      p = _zGMMUnitPDF( &gc->data, v, &gmm->method );
      zMatElemNC(pdf,j,i) = p;
      zVecElemNC(load_det,i) += gc->data.weight * p;
      j++;
    }
    i++;
  }
  zVecZero( nk );
  for( i=0; i<zVecDataSize(points); i++ ){
    j = 0;
    zListForEach( &gmm->glist, gc ){
      gamma = gc->data.weight * zMatElemNC(pdf,j,i) / zVecElemNC(load_det,i);
      eps += gamma - zMatElemNC(load,j,i);
      zMatElemNC(load,j,i) = gamma;
      zVecElemNC(nk,j) += gamma;
      j++;
    }
  }
  return zIsTiny( eps ) ? true : false;
}

/* log-likelihood of a Gaussian mixture model. */
static bool _zGMMLogLikelihood(zGMM *gmm, const zVec load_det)
{
  double l = 0;
  int i;

  for( i=0; i<zVecSizeNC(load_det); i++ )
    l += log( zVecElemNC(load_det,i) );
  if( zIsTiny( gmm->log_likelihood - l ) ) return true;
  gmm->log_likelihood = l;
  return false;
}

/* maximization phase of EM algorithm to estimate a Gaussian mixture model. */
static void _zGMMCreateEMMaximize(const zGMM *gmm, zVecData *points, const zMat load, const zVec nk)
{
  zGMMListCell *gc;
  int j;

  j = 0;
  zListForEach( &gmm->glist, gc ){
    zGMMLoadedMeanF( gmm, points, zMatRowBuf(load,j), zVecElemNC(nk,j), gc->data.core );
    _zGMMUnitLoadedCov( &gc->data, points, zMatRowBuf(load,j), zVecElemNC(nk,j), &gmm->method );
    gc->data.weight = zVecElemNC(nk,j) / zVecDataSize(points);
    j++;
  }
}

/* create a Gaussian mixture model based on EM algorithm. */
zGMM *zGMMCreateEM(zGMM *gmm, zVecData *points)
{
  zVecMultiCluster mc;
  zVecData cluster;
  zVecClusterListCell *cc;
  zGMMListCell *gc;
  zMat pdf, load;
  zVec load_det, nk;
  int k, i, iter = 0;

  if( !zVecMultiClusterInit( &mc, gmm->method.core_size ) ||
      !zVecClusterMethodCopy( &gmm->method, &mc.method ) )
    return NULL;

  k = zListSize( &gmm->glist );
  load = zMatAlloc( k, zVecDataSize(points) );
  pdf  = zMatAlloc( k, zVecDataSize(points) );
  load_det = zVecAlloc( zVecDataSize(points) );
  nk = zVecAlloc( k );
  if( !load || !pdf || !load_det || !nk ){
    ZALLOCERROR();
    gmm = NULL;
    goto TERMINATE;
  }
  /* initialize Gaussians by K-means++ */
  zVecMultiClusterKMeans( &mc, points, k );
  gc = zListTail( &gmm->glist );
  zListForEach( zVecMultiClusterClusterList(&mc), cc ){
    zVecDataAssignAddrList( &cluster, zVecClusterSampleList(&cc->data) );
    _zGMMUnitEstim( &gc->data, &cluster, &gmm->method );
    gc->data.weight = 1.0 / zListSize(zVecMultiClusterClusterList(&mc));
    gc = zListCellNext(gc);
  }
  zVecMultiClusterDestroy( &mc );
  /* iteration */
  ZM_ITER_INIT( iter );
  for( i=0; i<iter; i++ ){
    _zGMMCreateEMExpect( gmm, points, pdf, load, load_det, nk );
    if( _zGMMLogLikelihood( gmm, load_det ) )
      goto TERMINATE;
    _zGMMCreateEMMaximize( gmm, points, load, nk );
  }
  ZM_ITER_WARN( iter );
 TERMINATE:
  zMatFree( load );
  zMatFree( pdf );
  zVecFree( load_det );
  zVecFree( nk );
  return gmm;
}

/* probability density of a Gaussian mixture model at a point. */
double zGMMPDF(zGMM *gmm, const zVec p)
{
  zGMMListCell *gc;
  double pdf = 0;

  zListForEach( &gmm->glist, gc )
    pdf += gc->data.weight * _zGMMUnitPDF( &gc->data, p, &gmm->method );
  return pdf;
}

/* classify a point to the Gaussian model of a mixture model that most likely generates it. */
int zGMMClassify(zGMM *gmm, const zVec p)
{
  zGMMListCell *gc;
  double pdf, pdf_max = -HUGE_VAL;
  int i = 0, i_max = -1;

  zListForEach( &gmm->glist, gc ){
    if( ( pdf = gc->data.weight * _zGMMUnitPDF( &gc->data, p, &gmm->method ) ) > pdf_max ){
      pdf_max = pdf;
      i_max = i;
    }
    i++;
  }
  return i_max;
}

/* Akaike's Information Criterion. */
double zGMMAIC(const zGMM *gmm)
{
  return 2 * ( gmm->method.core_size * zListSize(&gmm->glist) - gmm->log_likelihood );
}

/* Bayesian Information Criterion. */
double zGMMBIC(const zGMM *gmm, zVecData *sample)
{
  return gmm->method.core_size * zListSize(&gmm->glist) * log( zVecDataSize(sample) ) -2 * gmm->log_likelihood;
}
