/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mva_cluster - multivariate analysis analysis: clustering.
 */

#include <zm/zm_mva.h>

/* ********************************************************** */
/* vector cluster class.
 * ********************************************************** */

/* create and initialize a vector cluster. */
zVecCluster *zVecClusterCreate(zVecCluster *c, int core_size)
{
  zListInit( zVecClusterSampleList(c) );
  if( !( c->core = zVecAlloc( core_size ) ) ){
    zVecClusterDestroy( c );
    return NULL;
  }
  c->var = HUGE_VAL;
  c->_sil = NULL;
  return c;
}

/* destroy a vector cluster. */
void zVecClusterDestroy(zVecCluster *c)
{
  zVecAddrListDestroy( zVecClusterSampleList(c) );
  zVecFree( c->core );
  zFree( c->_sil );
}

/* the maximum silhouette in a cluster. */
double zVecClusterMaxSilhouette(const zVecCluster *c)
{
  return c && c->_sil ? c->_sil[zListSize(zVecClusterSampleList(c))-1] : -HUGE_VAL;
}

/* print a vector cluster to a file. */
void zVecClusterFPrint(FILE *fp, const zVecCluster *c)
{
  int i = 0;
  zVecAddrListCell *vc;

  fprintf( fp, "%d members\n", zListSize(zVecClusterSampleList(c)) );
  zListForEach( zVecClusterSampleList(c), vc ){
    fprintf( fp, " %d: ", i++ );
    zVecFPrint( fp, vc->data );
  }
  fprintf( fp, " core: " );
  zVecFPrint( fp, c->core );
}

/* print data of vectors of a vector cluster to a file. */
void zVecClusterValueFPrint(FILE *fp, const zVecCluster *c)
{
  zVecAddrListCell *vc;

  zListForEach( zVecClusterSampleList(c), vc )
    zVecValueNLFPrint( fp, vc->data );
}

/* ********************************************************** */
/* methods for core and error computation
 * ********************************************************** */

/* a default function to compute error of a sample for clustering. */
static zVec _zVecClusterErrorDefault(const zVecClusterMethod *method, const zVec p, const zVec core, void *dummy, zVec err)
{
  return zVecSub( p, core, err );
}

/* a default function to compute the distance between two samples for clustering. */
static double _zVecClusterDistDefault(const zVecClusterMethod *method, const zVec p1, const zVec p2, void *dummy)
{
  return zVecDist( p1, p2 );
}

/* a default function to find core (typically, mean) for clustering. */
static zVec _zVecClusterCoreDefault(const zVecClusterMethod *method, zVecData *pl, void *dummy, zVec core)
{
  return zVecDataMean( pl, core );
}

/* a function to find medoid as the core for clustering. */
static double _zVecClusterDistSum(const zVecClusterMethod *method, zVecData *pl, zVec v)
{
  zVecData data;
  zVec p;
  double sum = 0;

  zVecDataAssignData( &data, pl ); /* to visit vectors with a cursor independent of that of pl */
  zVecDataRewind( &data );
  while( ( p = zVecDataFetch( &data ) ) )
    sum += zVecClusterMethodDistF( method, p, v );
  return sum;
}
static zVec _zVecClusterCoreMedoid(const zVecClusterMethod *method, zVecData *pl, void *dummy, zVec core)
{
  zVec p, mp;
  double d, dmin = HUGE_VAL;

  zVecDataRewind( pl );
  if( !( mp = zVecDataPeek( pl ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return NULL;
  }
  while( ( p = zVecDataFetch( pl ) ) ){
    if( ( d = _zVecClusterDistSum( method, pl, p ) ) < dmin ){
      dmin = d;
      mp = p;
    }
  }
  return zVecCopy( mp, core );
}

/* a default loaded mean computation function for clustering. */
static zVec _zVecClusterLoadedMeanDefault(const zVecClusterMethod *method, zVecData *pl, const double load[], double n, void *dummy, zVec mean)
{
  zVec p;
  int i = 0;

  zVecZero( mean );
  zVecDataRewind( pl );
  while( ( p = zVecDataFetch( pl ) ) )
    zVecCatDRC( mean, load[i++], p );
  return zVecDivDRC( mean, n );
}

/* a function to compute linear-sum error of a sample for clustering. */
zVec zVecClusterErrorLS(const zVecClusterMethod *method, const zVec p, const zVec core, void *dummy, zVec err)
{
  double xm, e;

  xm = zVecElem(p,zVecSizeNC(p)-1);
  zVecSetElem( p, zVecSizeNC(p)-1, 1 );
  e = zVecInnerProd(core,p) - xm;
  zVecSetElem( p, zVecSizeNC(p)-1, xm );
  zVecSetElem( err, 0, e );
  return err;
}

/* a function to find core of linear-sum for clustering. */
zVec zVecClusterCoreLS(const zVecClusterMethod *method, zVecData *pl, void *dummy, zVec core)
{
  zVec p;
  zMat c;
  zVec b;
  double xm;

  zVecDataRewind( pl );
  if( !( p = zVecDataPeek( pl ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return NULL;
  }
  c = zMatAllocSqr( zVecSizeNC(p) );
  b = zVecAlloc( zVecSizeNC(p) );
  if( !c || !b ){
    core = NULL;
    goto TERMINATE;
  }
  while( ( p = zVecDataFetch( pl ) ) ){
    xm = zVecElem(p,zVecSizeNC(p)-1);
    zVecSetElem( p, zVecSizeNC(p)-1, 1 );
    zMatAddDyadNC( c, p, p );
    zVecCatNCDRC( b, xm, p );
    zVecSetElem( p, zVecSizeNC(p)-1, xm );
  }
  zLESolveGauss( c, b, core );
 TERMINATE:
  zMatFree( c );
  zVecFree( b );
  return core;
}

/* a loaded-mean function of linear-sum for clustering. */
zVec zVecClusterLoadedMeanLS(const zVecClusterMethod *method, zVecData *pl, const double load[], double n, void *dummy, zVec mean)
{
  zVec p;
  zMat c;
  zVec b, g;
  double xm;
  int i = 0;

  zVecDataRewind( pl );
  if( !( p = zVecDataPeek( pl ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return NULL;
  }
  c = zMatAllocSqr( zVecSizeNC(p) );
  b = zVecAlloc( zVecSizeNC(p) );
  g = zVecAlloc( zVecSizeNC(p) );
  if( !c || !b || !g ){
    mean = NULL;
    goto TERMINATE;
  }
  while( ( p = zVecDataFetch( pl ) ) ){
    xm = zVecElem(p,zVecSizeNC(p)-1);
    zVecSetElem( p, zVecSizeNC(p)-1, 1 );
    zVecMulNC( p, load[i], g );
    zMatAddDyadNC( c, g, p );
    zVecCatNCDRC( b, load[i]*xm, p );
    zVecSetElem( p, zVecSizeNC(p)-1, xm );
    i++;
  }
  zLESolveGauss( c, b, mean );
 TERMINATE:
  zMatFree( c );
  zVecFree( b );
  zVecFree( g );
  return mean;
}

/* initialize methods for clustering. */
void zVecClusterMethodInit(zVecClusterMethod *method)
{
  /* core of a cluster */
  method->core_fp = NULL;
  method->core_util = NULL;
  method->core_size = 0;
  /* error between samples */
  method->error_fp = NULL;
  method->error = NULL;
  method->error_util = NULL;
  /* distance between samples */
  method->dist_fp = NULL;
  method->dist_util = NULL;
  /* loaded mean of a cluster */
  method->lm_fp = NULL;
  method->lm_util = NULL;
  method->_lerr = NULL;
}

/* set a function to find core of a cluster. */
zVecClusterMethod *zVecClusterMethodSetCoreFunc(zVecClusterMethod *method, int core_size, zVec (* fp)(const zVecClusterMethod*,zVecData*,void*,zVec), void *util)
{
  if( core_size <= 0 ){
    ZRUNERROR( ZM_ERR_MVA_INVALID_SIZE, core_size );
    return NULL;
  }
  method->core_size = core_size;
  method->core_fp = fp ? fp : _zVecClusterCoreDefault;
  method->core_util = util;
  return method;
}

/* set a function to compute error of a sample in a cluster. */
zVecClusterMethod *zVecClusterMethodSetErrorFunc(zVecClusterMethod *method, int error_size, zVec (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util)
{
  if( error_size <= 0 ){
    ZRUNERROR( ZM_ERR_MVA_INVALID_SIZE, error_size );
    return NULL;
  }
  zVecFree( method->error );
  method->error_fp = fp ? fp : _zVecClusterErrorDefault;
  method->error_util = util;
  return ( method->error = zVecAlloc( error_size ) ) ? method : NULL;
}

/* set a function to compute the distance between two samples in a cluster. */
zVecClusterMethod *zVecClusterMethodSetDistFunc(zVecClusterMethod *method, double (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util)
{
  method->dist_fp = fp ? fp : _zVecClusterDistDefault;
  method->dist_util = util;
  return method;
}

/* set a function to compute the loaded mean of samples (for GMM). */
zVecClusterMethod *zVecClusterMethodSetLoadedMeanFunc(zVecClusterMethod *method, zVec (* fp)(const zVecClusterMethod*,zVecData*,const double[],double,void*,zVec), void *util)
{
  if( !method->core_fp ){
    ZRUNERROR( ZM_ERR_MVA_NOCOREFUNC );
    return NULL;
  }
  if( !method->error_fp ){
    ZRUNERROR( ZM_ERR_MVA_NOERRORFUNC );
    return NULL;
  }
  if( !method->dist_fp ){
    ZRUNERROR( ZM_ERR_MVA_NODISTFUNC );
    return NULL;
  }
  if( method->_lerr ) zVecFree( method->_lerr );
  method->lm_fp = fp ? fp : _zVecClusterLoadedMeanDefault;
  method->lm_util = util;
  return ( method->_lerr = zVecAlloc( zVecSize(method->error) ) ) ? method : NULL;
}

/* set methods for clustering, where the core of a cluster is found by a given function, and
 * the error and distance between samples are the difference and the Euclidean distance. */
static zVecClusterMethod *_zVecClusterMethodSetSampleCore(zVecClusterMethod *method, int size, zVec (* core_fp)(const zVecClusterMethod*,zVecData*,void*,zVec))
{
  return zVecClusterMethodSetCoreFunc( method, size, core_fp, NULL ) &&
         zVecClusterMethodSetErrorFunc( method, size, NULL, NULL ) &&
         zVecClusterMethodSetDistFunc( method, NULL, NULL ) &&
         zVecClusterMethodSetLoadedMeanFunc( method, NULL, NULL ) ? method : NULL;
}

/* set default methods for clustering. */
zVecClusterMethod *zVecClusterMethodSetDefault(zVecClusterMethod *method, int size)
{
  zVecClusterMethodInit( method );
  return zVecClusterMethodSetMean( method, size );
}

/* set methods for clustering, where the core of a cluster is the mean of samples. */
zVecClusterMethod *zVecClusterMethodSetMean(zVecClusterMethod *method, int size)
{
  return _zVecClusterMethodSetSampleCore( method, size, _zVecClusterCoreDefault );
}

/* set methods for clustering, where the core of a cluster is the medoid of samples. */
zVecClusterMethod *zVecClusterMethodSetMedoid(zVecClusterMethod *method, int size)
{
  return _zVecClusterMethodSetSampleCore( method, size, _zVecClusterCoreMedoid );
}

/* set methods of linear-sum for clustering. */
zVecClusterMethod *zVecClusterMethodSetLS(zVecClusterMethod *method, void *util)
{
  return zVecClusterMethodSetCoreFunc( method, method->core_size, zVecClusterCoreLS, util ) &&
         zVecClusterMethodSetErrorFunc( method, 1, zVecClusterErrorLS, util ) &&
         zVecClusterMethodSetLoadedMeanFunc( method, zVecClusterLoadedMeanLS, util ) ? method : NULL;
}

/* copy methods for clustering. */
zVecClusterMethod *zVecClusterMethodCopy(const zVecClusterMethod *src, zVecClusterMethod *dest)
{
  return zVecClusterMethodSetCoreFunc( dest, src->core_size, src->core_fp, src->core_util ) &&
         zVecClusterMethodSetErrorFunc( dest, zVecSize(src->error), src->error_fp, src->error_util ) &&
         zVecClusterMethodSetDistFunc( dest, src->dist_fp, src->dist_util ) &&
         zVecClusterMethodSetLoadedMeanFunc( dest, src->lm_fp, src->lm_util ) ? dest : NULL;
}

/* destroy methods for clustering. */
void zVecClusterMethodDestroy(zVecClusterMethod *method)
{
  zVecFree( method->error );
  zVecFree( method->_lerr );
  zVecClusterMethodInit( method );
}

/* ********************************************************** */
/* multiple vecter clusters class.
 * ********************************************************** */

/* initialize multiple vector clusters. */
zVecMultiCluster *zVecMultiClusterInit(zVecMultiCluster *mc, int size)
{
  zListInit( zVecMultiClusterClusterList(mc) );
  return zVecClusterMethodSetDefault( &mc->method, size ) ? mc : NULL;
}

/* destroy clusters of multiple vector clusters, where methods are kept. */
static void _zVecMultiClusterDestroyCluster(zVecMultiCluster *mc)
{
  zVecClusterListCell *cc;

  while( !zListIsEmpty(zVecMultiClusterClusterList(mc)) ){
    zListDeleteHead( zVecMultiClusterClusterList(mc), &cc );
    zVecClusterDestroy( &cc->data );
    free( cc );
  }
}

/* allocate multiple vector clusters. */
zVecMultiCluster *zVecMultiClusterAlloc(zVecMultiCluster *mc, int n)
{
  zVecClusterListCell *cc;
  int i;

  _zVecMultiClusterDestroyCluster( mc );
  if( !mc->method.core_fp ){
    ZRUNERROR( ZM_ERR_MVA_NOCOREFUNC );
    return NULL;
  }
  for( i=0; i<n; i++ ){
    if( !( cc = zAlloc( zVecClusterListCell, 1 ) ) ){
      ZALLOCERROR();
      goto ERR;
    }
    if( !zVecClusterCreate( &cc->data, mc->method.core_size ) ){
      ZALLOCERROR();
      free( cc );
      goto ERR;
    }
    zListInsertHead( zVecMultiClusterClusterList(mc), cc );
  }
  return mc;

 ERR:
  _zVecMultiClusterDestroyCluster( mc );
  return NULL;
}

/* move a multiple cluster to another. */
bool zVecMultiClusterMoveTo(zVecMultiCluster *src, zVecMultiCluster *dest)
{
  if( src == dest ) return true;
  zVecMultiClusterDestroy( dest );
  zListMoveTo( zVecMultiClusterClusterList(src), zVecMultiClusterClusterList(dest) );
  dest->method = src->method; /* takes over the work vectors */
  zVecClusterMethodInit( &src->method );
  return true;
}

/* destroy multiple vector clusters. */
void zVecMultiClusterDestroy(zVecMultiCluster *mc)
{
  _zVecMultiClusterDestroyCluster( mc );
  zVecClusterMethodDestroy( &mc->method );
}

/* evenness of clusters. */
double zVecMultiClusterEvenness(const zVecMultiCluster *mc)
{
  zVecClusterListCell *cp;
  int size_min = INT_MAX, size_max = 0;

  zListForEach( zVecMultiClusterClusterList(mc), cp ){
    if( zListSize(zVecClusterSampleList(&cp->data)) < size_min )
      size_min = zListSize(zVecClusterSampleList(&cp->data));
    if( zListSize(zVecClusterSampleList(&cp->data)) > size_max )
      size_max = zListSize(zVecClusterSampleList(&cp->data));
  }
  return (double)size_max / size_min;
}

/* print multiple vector clusters to a file. */
void zVecMultiClusterFPrint(FILE *fp, const zVecMultiCluster *mc)
{
  int i = 0;
  zVecClusterListCell *cc;

  zListForEach( zVecMultiClusterClusterList(mc), cc ){
    fprintf( fp, "#cluster[%d] : ", i++ );
    zVecClusterFPrint( fp, &cc->data );
  }
}

/* print data of multiple vector clusters to files. */
void zVecMultiClusterValueFPrint(FILE *fp[], const zVecMultiCluster *mc)
{
  zVecClusterListCell *cc;
  int i = 0;

  zListForEach( zVecMultiClusterClusterList(mc), cc )
    zVecClusterValueFPrint( fp[i++], &cc->data );
}

/* print cores of each cluster of multiple vector clusters to files. */
void zVecMultiClusterCoreFPrint(FILE *fp[], const zVecMultiCluster *mc)
{
  zVecClusterListCell *cc;
  int i = 0;

  zListForEach( zVecMultiClusterClusterList(mc), cc )
    zVecValueNLFPrint( fp[i++], cc->data.core );
}

/* print vectors in a set of clusters to files with a common basename. */
bool zVecMultiClusterValuePrintFile(const zVecMultiCluster *mc, const char *basename)
{
  zVecClusterListCell *cp;
  char filename[BUFSIZ];
  FILE *fp;
  int i = 0;

  zListForEach( zVecMultiClusterClusterList(mc), cp ){
    sprintf( filename, "%s%d", basename, i++ );
    if( !( fp = fopen( filename, "w" ) ) ){
      ZOPENERROR( filename );
      return false;
    }
    zVecClusterValueFPrint( fp, &cp->data );
    fclose( fp );
  }
  return true;
}

/* ********************************************************** */
/* clustering based on K-means family
 * ********************************************************** */

#if DEBUG
/* for debug */
static void _zVecMultiClusterKMeansValuePrintFile(const zVecMultiCluster *mc, int step)
{
  FILE *fp;
  char filename[BUFSIZ];
  zVecClusterListCell *cc;
  int i;

  i = 0;
  zListForEach( zVecMultiClusterClusterList(mc), cc ){
    sprintf( filename, "%d_%d", step, i );
    fp = fopen( filename, "w" );
    zVecClusterValueFPrint( fp, &cc->data );
    fclose( fp );
    sprintf( filename, "%d_%dm", step, i );
    fp = fopen( filename, "w" );
    zVecValueNLFPrint( fp, cc->data.core );
    fclose( fp );
  }
}
#endif /* DEBUG */

/* compute variance of a vector cluster. */
static double _zVecMultiClusterVar(const zVecMultiCluster *mc, zVecCluster *c)
{
  zVecAddrListCell *pc;

  c->var = 0;
  zListForEach( zVecClusterSampleList(c), pc ){
    zVecMultiClusterErrorF( mc, pc->data, c->core );
    c->var += zVecSqrNorm( mc->method.error );
  }
  return ( c->var /= zListSize(zVecClusterSampleList(c)) );
}

/* find the core of a cluster. */
static zVec _zVecMultiClusterCore(zVecMultiCluster *mc, zVecCluster *c)
{
  zVecData data;

  zVecDataAssignAddrList( &data, zVecClusterSampleList(c) );
  return zVecMultiClusterCoreF( mc, &data, c->core );
}

/* assign all points to core points of clusters. */
static bool _zVecMultiClusterKMeansInitCluster(zVecMultiCluster *mc, zVecData *points)
{
  zVec p;
  double d, dmin;
  zVecClusterListCell *cp, *ccp;

  zVecDataRewind( points );
  while( ( p = zVecDataFetch( points ) ) ){
    dmin = HUGE_VAL;
    ccp = NULL;
    zListForEach( zVecMultiClusterClusterList(mc), cp ){
      if( p == zListTail(zVecClusterSampleList(&cp->data))->data ) goto CONTINUE;
      if( ( d = zVecMultiClusterDistF( mc, p, zListTail(zVecClusterSampleList(&cp->data))->data ) ) < dmin ){
        dmin = d;
        ccp = cp;
      }
    }
    if( !zVecAddrListInsertHead( zVecClusterSampleList(&ccp->data), p ) ) return false;
    CONTINUE: ;
  }
  return true;
}

/* arrange initial candidates of clusters for K-means based on KKZ method. */
static bool _zVecMultiClusterKMeansInitKKZ(zVecMultiCluster *mc, zVecData *points)
{
  zVec p, p_max = NULL;
  zVecClusterListCell *cp, *ccp;
  zVec mean;
  double d, dmax, dmin;

  zVecDataRewind( points );
  if( !( p = zVecDataPeek( points ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return false;
  }
  if( !( mean = zVecAlloc( zVecSizeNC(p) ) ) ) return false;
  if( !zVecDataMean( points, mean ) ){
    zVecFree( mean );
    return false;
  }
  /* first core point */
  dmax = 0;
  zVecDataRewind( points );
  while( ( p = zVecDataFetch( points ) ) ){
    if( ( d = zVecMultiClusterDistF( mc, p, mean ) ) > dmax ){
      dmax = d;
      p_max = p;
    }
  }
  zVecFree( mean );
  if( !p_max ) p_max = p; /* all points coincide with the mean */
  cp = zListTail( zVecMultiClusterClusterList(mc) );
  if( !zVecAddrListInsertTail( zVecClusterSampleList(&cp->data), p_max ) ) return false;
  /* second - k-th mean point */
  for( cp=zListCellNext(cp); cp!=zListRoot(zVecMultiClusterClusterList(mc)); cp=zListCellNext(cp) ){
    dmax = 0;
    p_max = NULL;
    zVecDataRewind( points );
    while( ( p = zVecDataFetch( points ) ) ){
      dmin = HUGE_VAL;
      for( ccp=zListTail(zVecMultiClusterClusterList(mc)); ccp!=cp; ccp=zListCellNext(ccp) )
        if( ( d = zVecMultiClusterDistF( mc, p, zListTail(zVecClusterSampleList(&ccp->data))->data ) ) < dmin )
          dmin = d;
      if( dmin > dmax ){
        dmax = dmin;
        p_max = p;
      }
    }
    if( !zVecAddrListInsertTail( zVecClusterSampleList(&cp->data), p_max ) ) return false;
  }
  return _zVecMultiClusterKMeansInitCluster( mc, points );
}

/* arrange initial candidates of clusters for K-means based on K-means++ method. */
static bool _zVecMultiClusterKMeansInitPP(zVecMultiCluster *mc, zVecData *points)
{
  zVec p, q = NULL;
  zVecClusterListCell *cp, *ccp;
  zVec score;
  double d, dmin, r, rate;
  int i;
  bool ret = false;

  if( zVecDataIsEmpty( points ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return false;
  }
  if( !( score = zVecAlloc( zVecDataSize(points) ) ) ) return false;
  /* first core point */
  i = zRandI( 0, zVecDataSize(points)-1 );
  zVecDataRewind( points );
  do{
    p = zVecDataFetch( points );
  } while( --i >= 0 );
  cp = zListTail( zVecMultiClusterClusterList(mc) );
  if( !zVecAddrListInsertTail( zVecClusterSampleList(&cp->data), p ) ) goto TERMINATE;
  /* second - k-th core point */
  for( cp=zListCellNext(cp); cp!=zListRoot(zVecMultiClusterClusterList(mc)); cp=zListCellNext(cp) ){
    i = 0;
    zVecDataRewind( points );
    while( ( p = zVecDataFetch( points ) ) ){
      for( dmin=HUGE_VAL, ccp=zListTail(zVecMultiClusterClusterList(mc)); ccp!=cp; ccp=zListCellNext(ccp) ){
        if( ( d = zVecMultiClusterDistF( mc, p, zListTail(zVecClusterSampleList(&ccp->data))->data ) ) < dmin )
          dmin = d;
      }
      zVecSetElemNC( score, i++, zSqr(dmin) );
    }
    zVecDivDRC( score, zVecElemSum( score ));
    /* roulette */
    r = zRandF( 0, 1 );
    rate = 0;
    zVecDataRewind( points );
    for( i=0; ( p = zVecDataFetch( points ) ); i++ ){
      q = p; /* the last point is chosen if the sum does not reach r due to round-off error */
      if( ( rate += zVecElemNC(score,i) ) >= r ) break;
    }
    if( !zVecAddrListInsertTail( zVecClusterSampleList(&cp->data), q ) ) goto TERMINATE;
  }
  ret = _zVecMultiClusterKMeansInitCluster( mc, points );
 TERMINATE:
  zVecFree( score );
  return ret;
}

/* recluster tentative clusters for K-means. */
static int _zVecMultiClusterKMeansRecluster(zVecMultiCluster *mc)
{
  zVecClusterListCell *cc1, *cc2, *cc;
  zVecAddrListCell *pc, *pc_prev;
  bool ismoved;
  double d, dmin;
  int i, iter = 0;

  ZM_ITER_INIT( iter );
  for( i=0; i<iter; i++ ){
    /* compute core of clusters */
    zListForEach( zVecMultiClusterClusterList(mc), cc1 ){
      _zVecMultiClusterCore( mc, &cc1->data );
      _zVecMultiClusterVar( mc, &cc1->data );
    }
    ismoved = false;
    zListForEach( zVecMultiClusterClusterList(mc), cc1 ){
      /* for each tentative cluster */
      zListForEach( zVecClusterSampleList(&cc1->data), pc ){ /* for each point */
        dmin = HUGE_VAL;
        cc = cc1;
        zListForEach( zVecMultiClusterClusterList(mc), cc2 ){ /* find the nearest core point */
          zVecMultiClusterErrorF( mc, pc->data, cc2->data.core );
          if( ( d = zVecSqrNorm( mc->method.error ) ) < dmin ){
            dmin = d;
            cc = cc2;
          }
        }
        if( cc != cc1 ){ /* move the point into nearer cluster */
          ismoved = true;
          pc_prev = zListCellPrev(pc);
          zListPurge( zVecClusterSampleList(&cc1->data), pc );
          zListInsertHead( zVecClusterSampleList(&cc->data), pc );
          pc = pc_prev;
        }
      }
    }
    if( ismoved == false ) return i; /* clusters settled */
  }
  ZM_ITER_WARN( iter );
  return iter;
}

/* clustering of vectors by K-means with KKZ initialization. */
int zVecMultiClusterKMeansKKZ(zVecMultiCluster *mc, zVecData *points, int k)
{
  if( !zVecMultiClusterAlloc( mc, k ) ) return -1;
  if( !_zVecMultiClusterKMeansInitKKZ( mc, points ) ) return -1;
  return _zVecMultiClusterKMeansRecluster( mc );
}

/* clustering of vectors by K-means++. */
int zVecMultiClusterKMeans(zVecMultiCluster *mc, zVecData *points, int k)
{
  if( !zVecMultiClusterAlloc( mc, k ) ) return -1;
  if( !_zVecMultiClusterKMeansInitPP( mc, points ) ) return -1;
  return _zVecMultiClusterKMeansRecluster( mc );
}

/* clustering of vectors by K-medoids. */
int zVecMultiClusterKMedoids(zVecMultiCluster *mc, zVecData *points, int k)
{
  zVec p;

  zVecDataRewind( points );
  if( !( p = zVecDataPeek( points ) ) ){
    ZRUNERROR( ZM_ERR_MVA_EMPTYSET );
    return -1;
  }
  if( !zVecMultiClusterSetMedoid( mc, zVecSizeNC(p) ) ) return -1;
  return zVecMultiClusterKMeans( mc, points, k );
}

/* ********************************************************** */
/* silhouette analysis
 * ********************************************************** */

/* average distance between a vector and those in a list. */
static double _zVecClusterListDistAve(const zVecClusterMethod *method, const zVecAddrList *pl, zVec v)
{
  zVecAddrListCell *pp;
  double sum = 0;

  zListForEach( pl, pp )
    sum += zVecClusterMethodDistF( method, pp->data, v );
  return sum / zListSize(pl);
}

/* compute the mean silhouette of a set of clusters. */
double zVecMultiClusterMeanSilhouette(zVecMultiCluster *mc)
{
  zVecClusterListCell *cp, *ccp;
  zVecAddrListCell *pp;
  double a, b, b_tmp, score = 0;
  int i, n = 0;

  zListForEach( zVecMultiClusterClusterList(mc), cp ){
    zFree( cp->data._sil );
    if( !( cp->data._sil = zAlloc( double, zListSize(zVecClusterSampleList(&cp->data)) ) ) ){
      ZALLOCERROR();
      return NAN;
    }
    i = 0;
    zListForEach( zVecClusterSampleList(&cp->data), pp ){
      a = _zVecClusterListDistAve( &mc->method, zVecClusterSampleList(&cp->data), pp->data ); /* intra-cluster distance */
      b = HUGE_VAL;
      zListForEach( zVecMultiClusterClusterList(mc), ccp ){
        if( ccp == cp ) continue;
        if( ( b_tmp = _zVecClusterListDistAve( &mc->method, zVecClusterSampleList(&ccp->data), pp->data ) ) < b )
          b = b_tmp; /* inter-cluster distance */
      }
      score += cp->data._sil[i++] = ( b - a ) / zMax( a, b ); /* silhouette of the sample */
    }
    zDataSort( cp->data._sil, zListSize(zVecClusterSampleList(&cp->data)) );
    n += zListSize(zVecClusterSampleList(&cp->data));
  }
  return score / n;
}

/* print silhouettes of a vector cluster to a file. */
static bool _zVecClusterSilhouetteFPrint(FILE *fp, const zVecCluster *c, int offset)
{
  int i;

  if( !c->_sil ){
    ZRUNWARN( ZM_WARN_MVA_NOSILHOUETTE );
    return false;
  }
  for( i=0; i<zListSize(zVecClusterSampleList(c)); i++ ){
    fprintf( fp, "0, %d\n", offset + i );
    fprintf( fp, "%f, %d\n\n", c->_sil[i], offset + i );
  }
  return true;
}

/* print silhouettes of a set of vector clusters to files. */
bool zVecMultiClusterSilhouettePrintFile(const zVecMultiCluster *mc, const char *basename)
{
  zVecClusterListCell *cp;
  int i = 0, offset = 0;
  char filename[BUFSIZ];
  FILE *fp;

  zListForEach( zVecMultiClusterClusterList(mc), cp ){
    sprintf( filename, "%s%d", basename, i++ );
    if( !( fp = fopen( filename, "w" ) ) ){
      ZOPENERROR( filename );
      return false;
    }
    if( !_zVecClusterSilhouetteFPrint( fp, &cp->data, offset ) ) return false;
    offset += zListSize(zVecClusterSampleList(&cp->data));
  }
  return true;
}

/* ********************************************************** */
/*! \brief clustering based on X-means
 *//* ******************************************************* */

#define ZM_XMEANS_MINSIZE    10 /* clusters smaller than this are not divided */
#define ZM_XMEANS_MINSUBSIZE  5 /* divisions into subclusters smaller than this are cancelled */

/* merge subclusters with original. */
static void _zVecMultiClusterMerge(zVecMultiCluster *mc, zVecClusterListCell *vc, zVecMultiCluster *submc)
{
  zVecClusterListCell *prev, *next;

  prev = zListCellPrev(vc);
  next = zListCellNext(vc);
  zVecClusterDestroy( &vc->data );
  free( vc );
  zListCellBind( prev, zListTail(zVecMultiClusterClusterList(submc)) );
  zListCellBind( zListHead(zVecMultiClusterClusterList(submc)), next );
  zListSize(zVecMultiClusterClusterList(mc)) += zListSize(zVecMultiClusterClusterList(submc)) - 1;
  zListInit( zVecMultiClusterClusterList(submc) );
  zVecMultiClusterDestroy( submc );
}

/* initialize clusters for X-means. */
static bool _zVecMultiClusterXMeansInit(zVecMultiCluster *mc, zVecData *points)
{
  zVecClusterListCell *vc;
  zVec p;

  vc = zListHead(zVecMultiClusterClusterList(mc));
  zVecDataRewind( points );
  while( ( p = zVecDataFetch( points ) ) )
    if( !zVecAddrListInsertHead( zVecClusterSampleList(&vc->data), p ) ) return false;
  _zVecMultiClusterCore( mc, &vc->data );
  _zVecMultiClusterVar( mc, &vc->data );
  return true;
}

/* find maximum error in a cluster from the mean value. */
static double _zVecClusterMaxError(const zVecCluster *c, const zVecClusterMethod *method)
{
  zVecAddrListCell *vc;
  double dmax = 0, d;

  zListForEach( zVecClusterSampleList(c), vc ){
    zVecClusterMethodErrorF( method, vc->data, c->core );
    if( ( d = zVecNorm( method->error ) ) > dmax ) dmax = d;
  }
  return dmax;
}

/* check if the original cluster is kept rather than divided based on hyperdensity of clusters. */
static bool _zVecMultiClusterXMeansCheckDensity(const zVecClusterMethod *method, const zVecCluster *c, const zVecCluster *c1, const zVecCluster *c2)
{
  double rm, rm1, rm2;

  /* original cluster */
  rm = pow( _zVecClusterMaxError( c, method ), zVecSizeNC(method->error) );
  /* bidivided clusters */
  rm1 = pow( _zVecClusterMaxError( c1, method ), zVecSizeNC(method->error) );
  rm2 = pow( _zVecClusterMaxError( c2, method ), zVecSizeNC(method->error) );
  return rm <= rm1 + rm2;
}

/* -2 times the maximum log-likelihood of samples in a cluster, which is a part of n samples, for an
 * isotropic Gaussian distribution, where the common constant n d log(2 pi) is omitted.
 * var is the mean squared norm of d-dimensional errors, namely, d times the variance of each component. */
static double _zVecClusterXMeansLogLikelihood(const zVecClusterMethod *method, const zVecCluster *c, int n)
{
  int nc, d;

  nc = zListSize(zVecClusterSampleList(c));
  d = zVecSizeNC(method->error);
  return nc * ( d * ( log( c->var / d ) + 1 ) - 2 * log( (double)nc / n ) );
}

/* check if the original cluster is kept rather than divided based on BIC.
 * The parameters are the core and the variance for the original cluster, and the cores, the variances
 * and the mixing ratio for the subclusters. */
static bool _zVecMultiClusterXMeansCheckBIC(const zVecClusterMethod *method, const zVecCluster *c, const zVecCluster *c1, const zVecCluster *c2)
{
  int n;
  double bic1, bic2;

  n = zListSize(zVecClusterSampleList(c));
  bic1 = _zVecClusterXMeansLogLikelihood( method, c, n ) + ( method->core_size + 1 ) * log(n);
  bic2 = _zVecClusterXMeansLogLikelihood( method, c1, n ) + _zVecClusterXMeansLogLikelihood( method, c2, n )
       + ( 2 * ( method->core_size + 1 ) + 1 ) * log(n);
  return bic1 <= bic2;
}

/* test if the original cluster is kept rather than divided into the subclusters. */
static bool _zVecMultiClusterXMeansTest(const zVecMultiCluster *mc, const zVecCluster *c, const zVecMultiCluster *submc, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*))
{
  zVecCluster *c1, *c2;

  c1 = &zListHead(zVecMultiClusterClusterList(submc))->data;
  c2 = &zListTail(zVecMultiClusterClusterList(submc))->data;
  if( zListSize(zVecClusterSampleList(c1)) < ZM_XMEANS_MINSUBSIZE ||
      zListSize(zVecClusterSampleList(c2)) < ZM_XMEANS_MINSUBSIZE )
    return true; /* avoid isolating a few outliers */
  return testfunc( &mc->method, c, c1, c2 );
}

/* check if all samples in a cluster coincide with each other. */
static bool _zVecClusterIsCoincident(const zVecCluster *c, const zVecClusterMethod *method)
{
  zVecAddrListCell *vc;

  zListForEach( zVecClusterSampleList(c), vc )
    if( zVecClusterMethodDistF( method, vc->data, zListTail(zVecClusterSampleList(c))->data ) > 0 ) return false;
  return true;
}

/* internal function for recursive call of X-means method. */
static int _zVecMultiClusterXMeans(zVecMultiCluster *mc, zVecClusterListCell *cc, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*))
{
  zVecMultiCluster submc;
  zVecData data;
  int iter, iter1, iter2;

  /* ignore a cluster which is too small or cannot be divided */
  if( zListSize(zVecClusterSampleList(&cc->data)) < ZM_XMEANS_MINSIZE ||
      _zVecClusterIsCoincident( &cc->data, &mc->method ) ) return 0;
  if( !zVecMultiClusterInit( &submc, mc->method.core_size ) ||
      !zVecMultiClusterMethodCopy( mc, &submc ) ){
    zVecMultiClusterDestroy( &submc );
    return -1;
  }

  zVecDataAssignAddrList( &data, zVecClusterSampleList(&cc->data) );
  if( ( iter = zVecMultiClusterKMeans( &submc, &data, 2 ) ) < 0 ){
    zVecMultiClusterDestroy( &submc );
    return -1;
  }
  if( _zVecMultiClusterXMeansTest( mc, &cc->data, &submc, testfunc ) ){
    zVecMultiClusterDestroy( &submc );
    return 0;
  }
  iter1 = _zVecMultiClusterXMeans( &submc, zListHead(zVecMultiClusterClusterList(&submc)), testfunc );
  iter2 = _zVecMultiClusterXMeans( &submc, zListTail(zVecMultiClusterClusterList(&submc)), testfunc );
  _zVecMultiClusterMerge( mc, cc, &submc );
  return iter1 < 0 || iter2 < 0 ? -1 : iter + iter1 + iter2;
}

/* cluster vectors by X-means method. */
int zVecMultiClusterXMeans(zVecMultiCluster *mc, zVecData *points, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*))
{
  if( !zVecMultiClusterAlloc( mc, 1 ) ) return -1;
  if( !_zVecMultiClusterXMeansInit( mc, points ) ) return -1;
  return _zVecMultiClusterXMeans( mc, zListHead(zVecMultiClusterClusterList(mc)), testfunc );
}

/* cluster vectors by X-means method based on hyperdensity. */
int zVecMultiClusterXMeansDensity(zVecMultiCluster *mc, zVecData *points)
{
  return zVecMultiClusterXMeans( mc, points, _zVecMultiClusterXMeansCheckDensity );
}

/* cluster vectors by X-means method based on BIC. */
int zVecMultiClusterXMeansBIC(zVecMultiCluster *mc, zVecData *points)
{
  return zVecMultiClusterXMeans( mc, points, _zVecMultiClusterXMeansCheckBIC );
}
