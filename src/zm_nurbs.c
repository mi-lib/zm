/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_nurbs - NURBS curve.
 */

#include <zm/zm_nurbs.h>

/* B-spline parameter */

/* allocate B-spline parameter. */
zBSplineParam *zBSplineParamAlloc(zBSplineParam *param, int order, int nc, int slice)
{
  zBSplineParamInit( param );
  if( !( param->knot = zVecAlloc( nc + order + 1 ) ) ) return NULL;
  param->order = order;
  zBSplineParamSetSlice( param, slice != 0 ? slice : ZM_BSPLINE_DEFAULT_SLICE );
  return param;
}

/* free B-spline parameters. */
void zBSplineParamFree(zBSplineParam *param)
{
  zVecFree( param->knot );
  zBSplineParamInit( param );
}

/* copy B-spline parameters. */
zBSplineParam *zBSplineParamCopy(const zBSplineParam *src, zBSplineParam *dest)
{
  if( src->order != dest->order ){
    ZRUNERROR( ZM_ERR_NURBS_ORDERMISMATCH, src->order, dest->order );
    return NULL;
  }
  if( !zVecSizeEqual( src->knot, dest->knot ) ){
    ZRUNERROR( ZM_ERR_NURBS_KNOTNUMMISMATCH, zVecSize(src->knot), zVecSize(dest->knot) );
    return NULL;
  }
  zBSplineParamSetSlice( dest, src->slice );
  zVecCopyNC( src->knot, dest->knot );
  return dest;
}

/* clone B-spline parameters. */
zBSplineParam *zBSplineParamClone(const zBSplineParam *src, zBSplineParam *dest)
{
  if( !( dest->knot = zVecClone( src->knot ) ) ) return NULL;
  dest->order = src->order;
  dest->slice = src->slice;
  return dest;
}

/* initialize knots of a B-spline parameter. */
void zBSplineParamKnotInit(zBSplineParam *param)
{
  int j, nc;

  nc = zBSplineParamCPNum( param );
  for( j=0; j<=param->order; j++ )
    zBSplineParamSetKnot( param, j, 0 );
  for( ; j<=nc; j++ )
    zBSplineParamSetKnot( param, j, zBSplineParamKnot(param,j-1) + 1 );
  for( ; j<zBSplineParamKnotNum(param); j++ )
    zBSplineParamSetKnot( param, j, zBSplineParamKnot(param,j-1) );
}

/* normalize knot vector of a B-spline parameter. */
void zBSplineParamKnotNormalize(zBSplineParam *param)
{
  zVecShiftDRC( param->knot, -zVecElemNC(param->knot,0) );
  zVecDivDRC( param->knot, zVecElemNC(param->knot,zVecSizeNC(param->knot)-1) );
}

/*! \brief scale knot vector of a B-spline parameter. */
void zBSplineParamKnotScale(zBSplineParam *param, double knot_s, double knot_e)
{
  zBSplineParamKnotNormalize( param );
  zVecScaleUniform( param->knot, knot_s, knot_e, param->knot );
}

/* find a knot segment that includes the given parameter. */
int zBSplineParamSeg(const zBSplineParam *param, double t)
{
  int i, j, k, nc;

  nc = zBSplineParamCPNum( param );
  for( i=param->order, j=nc; ; ){
    while( zBSplineParamKnot(param,i+1) == zBSplineParamKnot(param,i) ) i++;
    while( zBSplineParamKnot(param,j-1) == zBSplineParamKnot(param,j) ) j--;
    if( j <= i + 1 ) break;
    k = ( i + j ) / 2;
    if( zBSplineParamKnot(param,k) > t )
      j = k;
    else
      i = k;
  }
  return i;
}

/* basis function of B-spline family. */
double zBSplineParamBasis(const zBSplineParam *param, double t, int i, int r, int seg)
{
  double t1, tr1, b = 0;

  if( r == 0 )
    return i == seg ? 1 : 0;
  if( i + r >= seg ){
    t1  = zBSplineParamKnot(param,i);
    tr1 = zBSplineParamKnot(param,i+r);
    if( tr1 != t1 )
      b += ( t - t1 ) / ( tr1 - t1 ) * zBSplineParamBasis(param,t,i,r-1,seg);
  }
  if( i <= seg ){
    t1  = zBSplineParamKnot(param,i+1);
    tr1 = zBSplineParamKnot(param,i+r+1);
    if( tr1 != t1 )
      b += ( tr1 - t ) / ( tr1 - t1 ) * zBSplineParamBasis(param,t,i+1,r-1,seg);
  }
  return b;
}

/* derivative of the basis function of B-spline family. */
double zBSplineParamBasisDiff(const zBSplineParam *param, double t, int i, int r, int seg, int diff)
{
  double dt, b = 0;

  if( diff == 0 )
    return zBSplineParamBasis( param, t, i, r, seg );
  if( diff > param->order + 1 || diff < 0 ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_DIFFNUM, diff, param->order + 1 );
    return 0;
  }
  if( i >= seg - r && ( dt = zBSplineParamKnot(param,i+r) - zBSplineParamKnot(param,i) ) != 0 )
    b += zBSplineParamBasisDiff(param,t,i,r-1,seg,diff-1) / dt;
  if( i <= seg && ( dt = zBSplineParamKnot(param,i+r+1) - zBSplineParamKnot(param,i+1) ) != 0 )
    b -= zBSplineParamBasisDiff(param,t,i+1,r-1,seg,diff-1) / dt;
  return b * r;
}

/* recursive computation of all the nonzero basis functions at a parameter t on a segment seg, where the
 * dup-th knot is duplicated if it is not negative. diff is for the derivatives with respect to t. */
static void _zBSplineParamBasisRecur(const zBSplineParam *param, double t, int seg, int dup, double *basis, double *diff)
{
  int i, r, k;
  double b, tl, tr;

  basis[0] = 1;
  for( r=1; r<=param->order; r++ ){
    if( diff && r == param->order ) memcpy( diff, basis, sizeof(double)*r );
    for( b=0, i=0; i<r; i++ ){
      k = seg + 1 - r + i;
      tl = zBSplineParamKnot(param,dup>=0&&k>dup?k-1:k);
      k = seg + 1 + i;
      tr = zBSplineParamKnot(param,dup>=0&&k>dup?k-1:k);
      basis[i] /= tr - tl;
      tl = ( t - tl ) * basis[i];
      basis[i] = b + ( tr - t ) * basis[i];
      b = tl;
    }
    basis[r] = b;
  }
}

/* all nonzero basis functions of B-spline family and their derivatives. */
int zBSplineParamBasisAll(const zBSplineParam *param, double t, double *basis, double *diff)
{
  int seg, i, r;
  double b;

  seg = zBSplineParamSeg( param, t );
  _zBSplineParamBasisRecur( param, t, seg, -1, basis, diff );
  if( diff ){
    diff[param->order] = 0;
    for( r=param->order, i=r; i>=0; i-- ){
      b = i > 0 ? diff[i-1] / ( zBSplineParamKnot(param,seg+i) - zBSplineParamKnot(param,seg+i-r) ) : 0;
      if( i < r ) b -= diff[i] / ( zBSplineParamKnot(param,seg+i+1) - zBSplineParamKnot(param,seg+i+1-r) );
      diff[i] = r * b;
    }
  }
  return seg;
}

/* derivatives of all nonzero basis functions of B-spline family with respect to knots. */
int zBSplineParamBasisKnotDiff(const zBSplineParam *param, double t, double *diff)
{
  int seg, order, i, j, k, l;
  double d;

  seg = zBSplineParamSeg( param, t );
  order = param->order;
  for( k=seg-order+1; k<=seg+order; k++, diff+=order+1 ){
    if( k <= order || k >= zBSplineParamCPNum(param) ){ /* knots at the ends */
      for( i=0; i<=order; i++ ) diff[i] = 0;
      continue;
    }
    /* The derivative of the i-th basis function is d_{i+1} - d_i, where d_i is the i-th basis function with
     * the k-th knot duplicated over the interval from the i-th to the (i+order)-th knots. */
    l = k <= seg ? seg + 1 : seg;
    _zBSplineParamBasisRecur( param, t, l, k, diff, NULL );
    for( i=0; i<=order; i++ ){
      j = l - order + i;
      d = j >= k - order && j <= k ? zBSplineParamKnot(param,j+order) - zBSplineParamKnot(param,j) : 0;
      diff[i] = d > 0 ? diff[i] / d : 0;
    }
    if( k <= seg ){
      for( i=order; i>0; i-- ) diff[i] -= diff[i-1];
    } else{
      for( i=0; i<order; i++ ) diff[i] = diff[i+1] - diff[i];
      diff[order] = -diff[order];
    }
  }
  return seg;
}

/* NURBS */

/* initialize a NURBS curve. */
zNURBS *zNURBSInit(zNURBS *nurbs)
{
  zBSplineParamInit( &nurbs->param );
  zArrayInit( &nurbs->cparray );
  return nurbs;
}

/* allocate a NURBS curve. */
bool zNURBSAlloc(zNURBS *nurbs, int dim, int size, int order)
{
  int i;

  zNURBSInit( nurbs );
  if( order < 0 || size <= order ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_ORDER, order, size );
    return false;
  }
  if( !zBSplineParamAlloc( &nurbs->param, order, size, 0 ) )
    return false;
  zArrayAlloc( &nurbs->cparray, zNURBSCPCell, size );
  if( zNURBSCPNum(nurbs) == 0 ){
    ZALLOCERROR();
    zNURBSDestroy( nurbs );
    return false;
  }
  zBSplineParamKnotInit( &nurbs->param );
  for( i=0; i<size; i++ ){
    zNURBSSetWeight( nurbs, i, ZM_NURBS_DEFAULT_CP_WEIGHT );
    if( !( zNURBSCP(nurbs,i) = zVecAlloc( dim ) ) ){
      zNURBSDestroy( nurbs );
      return false;
    }
  }
  return true;
}

/* create a NURBS curve. */
bool zNURBSCreate(zNURBS *nurbs, const zSeq *seq, int order)
{
  int i = 0;
  zSeqCell *cp;

  if( zListIsEmpty(seq) ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_ORDER, order, 0 );
    return false;
  }
  if( !zNURBSAlloc( nurbs, zVecSize(zListTail(seq)->data.v), zListSize(seq), order ) )
    return false;
  zListForEachRew( seq, cp ){
    if( !zVecCopy( cp->data.v, zNURBSCP(nurbs,i) ) ){
      zNURBSDestroy( nurbs );
      return false;
    }
    i++;
  }
  return true;
}

/* destroy a NURBS curve. */
void zNURBSDestroy(zNURBS *nurbs)
{
  int i;

  zBSplineParamFree( &nurbs->param );
  for( i=0; i<zNURBSCPNum(nurbs); i++ )
    zVecFree( zNURBSCP(nurbs,i) );
  zArrayFree( &nurbs->cparray );
}

/* clone a NURBS curve. */
zNURBS *zNURBSClone(const zNURBS *src, zNURBS *dest)
{
  int i;

  zNURBSInit( dest );
  if( !zBSplineParamClone( &src->param, &dest->param ) ) return NULL;
  if( zNURBSCPNum(src) > 0 ){
    zArrayAlloc( &dest->cparray, zNURBSCPCell, zNURBSCPNum(src) );
    if( zNURBSCPNum(dest) != zNURBSCPNum(src) ) goto ZNURBS_CLONE_ERROR;
    for( i=0; i<zNURBSCPNum(src); i++ ){
      if( !( zNURBSCP(dest,i) = zVecClone( zNURBSCP(src,i) ) ) ) goto ZNURBS_CLONE_ERROR;
      zNURBSSetWeight( dest, i, zNURBSWeight(src,i) );
    }
  }
  return dest;

 ZNURBS_CLONE_ERROR:
  zNURBSDestroy( dest );
  return NULL;
}

/* compute a vector on a NURBS curve. */
zVec zNURBSVec(const zNURBS *nurbs, double t, zVec v)
{
  int s, i;
  double b, den;

  zVecZero( v );
  s = zBSplineParamSeg( &nurbs->param, t );
  for( den=0, i=s-nurbs->param.order; i<=s; i++ ){
    b = zNURBSWeight(nurbs,i) * zBSplineParamBasis(&nurbs->param,t,i,nurbs->param.order,s);
    den += b;
    zVecCatNCDRC( v, b, zNURBSCP(nurbs,i) );
  }
  return zIsTiny(den) ?
    zVecCopy( zNURBSCP(nurbs,0), v ) : zVecDivDRC( v, den );
}

/* derivative of the denominator of NURBS. */
static double _zNURBSDenDiff(const zNURBS *nurbs, double t, int s, int diff)
{
  int i;
  double den;

  for( den=0, i=s-nurbs->param.order; i<=s; i++ )
    den += zNURBSWeight(nurbs,i) * zBSplineParamBasisDiff(&nurbs->param,t,i,nurbs->param.order,s,diff);
  return den;
}

/* compute the derivative a NURBS curve. */
zVec zNURBSVecDiff(const zNURBS *nurbs, double t, int diff, zVec v)
{
  int s, i;
  double den, b;
  zVec tmp;

  if( diff == 0 )
    return zNURBSVec( nurbs, t, v );
  if( diff > nurbs->param.order + 1 || diff < 0 ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_DIFFNUM, diff, nurbs->param.order + 1 );
    return NULL;
  }
  if( ( tmp = zVecAlloc( zVecSize(zNURBSCP(nurbs,0)) ) ) == NULL ){
    ZALLOCERROR();
    return NULL;
  }
  zVecZero( v );
  s = zBSplineParamSeg( &nurbs->param, t );
  for( den=0, i=s-nurbs->param.order; i<=s; i++ ){
    b = zNURBSWeight(nurbs,i) * zBSplineParamBasisDiff(&nurbs->param,t,i,nurbs->param.order,s,diff);
    den += zNURBSWeight(nurbs,i) * zBSplineParamBasis(&nurbs->param,t,i,nurbs->param.order,s);
    zVecCatNCDRC( v, b, zNURBSCP(nurbs,i) );
  }
  for( i=1; i<diff+1; i++ ){
    if( !zNURBSVecDiff( nurbs, t, diff-i, tmp ) ) break;
    zVecCatNCDRC( v, -zCombination(diff,i)*_zNURBSDenDiff(nurbs,t,s,i), tmp );
  }
  zVecFree( tmp );
  return zIsTiny(den) ?
    zVecCopy( zNURBSCP(nurbs,0), v ) : zVecDivDRC( v, den );
}

/* nearest neighbor on a NURBS curve. */
#define ZNURBS_NN_DIV 30
double zNURBSVecNN(const zNURBS *nurbs, const zVec v, zVec nn)
{
  double s1, s2, s1old, s2old, sj;
  double d, dmin1, dmin2;
  zVec vs;
  int i, j, iter = 0;

  if( !( vs = zVecAlloc( zVecSizeNC(v) ) ) )
    return zBSplineParamKnotS(&nurbs->param); /* dummy */
  s1 = zBSplineParamKnotS(&nurbs->param);
  s2 = zBSplineParamKnotE(&nurbs->param);

  dmin1 = dmin2 = HUGE_VAL;
  ZM_ITER_INIT( iter );
  for( i=0; i<iter; i++ ){
    s1old = s1;
    s2old = s2;
    for( j=0; j<=ZNURBS_NN_DIV; j++ ){
      sj = (s2old-s1old)*j/ZNURBS_NN_DIV + s1old;
      zNURBSVec( nurbs, sj, vs );
      d = zVecDist( v, vs );
      if( d < dmin1 ){
        dmin2 = dmin1; s2 = s1;
        dmin1 = d;     s1 = sj;
      } else
      if( d < dmin2 ){
        dmin2 = d;
        s2 = sj;
      }
    }
    if( zEqual( s1, s2, zTOL ) || zEqual( dmin1, dmin2, zTOL ) ) break;
  }
  zNURBSVec( nurbs, ( sj = 0.5*(s1+s2) ), nn );
  zVecFree( vs );
  return sj;
}

/* for debug */

/* print control points of a NURBS curve out to a file. */
void zNURBSCPFPrint(FILE *fp, const zNURBS *nurbs)
{
  int i;

  for( i=0; i<zNURBSCPNum(nurbs); i++ ){
    fprintf( fp, "[%03d] (%g) ", i, zNURBSWeight(nurbs,i) );
    zVecFPrint( fp, zNURBSCP(nurbs,i) );
  }
}

/* parse ZTK format */

static void *_zNURBSKnotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  if( ((zNURBS*)obj)->param.knot ){
    ZRUNWARN( ZM_ERR_NURBS_KNOTALREADY );
    zVecFree( ((zNURBS*)obj)->param.knot );
  }
  return ( ((zNURBS*)obj)->param.knot = zVecFromZTK( ztk ) ) ? obj : NULL;
}
static void *_zNURBSSliceFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zNURBSSetSlice( (zNURBS*)obj, ZTKInt( ztk ) );
  return obj;
}
static void *_zNURBSSizeFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int size;
  if( zNURBSCPNum((zNURBS*)obj) > 0 ){
    ZRUNWARN( ZM_ERR_NURBS_CPALREADY );
    zArrayFree( &((zNURBS*)obj)->cparray );
  }
  size = ZTKInt( ztk );
  zArrayAlloc( &((zNURBS*)obj)->cparray, zNURBSCPCell, size );
  return zArraySize(&((zNURBS*)obj)->cparray) == size ? obj : NULL;
}
static void *_zNURBSCPFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int j;
  j = ZTKInt( ztk );
  if( !zArrayPosIsValid( &((zNURBS*)obj)->cparray, j ) ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_CP );
    return NULL;
  }
  zNURBSSetWeight( ((zNURBS*)obj), j, ZTKDouble(ztk) );
  return ( zNURBSCP(((zNURBS*)obj),j) = zVecFromZTK( ztk ) ) ? obj : NULL;
}

static bool _zNURBSKnotFPrint(FILE *fp, int i, const void *obj){
  if( zVecSizeNC(((zNURBS*)obj)->param.knot) <= 0 ) return false;
  zVecFPrint( fp, ((zNURBS*)obj)->param.knot );
  return true;
}
static bool _zNURBSSliceFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d\n", zNURBSSlice((zNURBS*)obj) );
  return true;
}
static bool _zNURBSSizeFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d\n", zNURBSCPNum((zNURBS*)obj) );
  return true;
}

static const ZTKPrp __ztk_prp_nurbs[] = {
  { ZTK_KEY_ZM_NURBS_KNOT,  1, _zNURBSKnotFromZTK, _zNURBSKnotFPrint },
  { ZTK_KEY_ZM_NURBS_SIZE,  1, _zNURBSSizeFromZTK, _zNURBSSizeFPrint },
  { ZTK_KEY_ZM_NURBS_CP,   -1, _zNURBSCPFromZTK, NULL },
  { ZTK_KEY_ZM_NURBS_SLICE, 1, _zNURBSSliceFromZTK, _zNURBSSliceFPrint },
};

/* read a  NURBS from a ZTK format processor. */
zNURBS *zNURBSFromZTK(zNURBS *nurbs, ZTK *ztk)
{
  zNURBSInit( nurbs );
  if( !_ZTKEvalKey( nurbs, NULL, ztk, __ztk_prp_nurbs ) ){
    zNURBSDestroy( nurbs );
    return NULL;
  }
  if( ( nurbs->param.order = zNURBSKnotNum(nurbs) - zNURBSCPNum(nurbs) - 1 ) <= 0 ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_KNOTSIZE, zNURBSKnotNum(nurbs), zNURBSCPNum(nurbs) + 1 );
    zNURBSDestroy( nurbs );
    return NULL;
  }
  return nurbs;
}

/* print out a NURBS to a file. */
void zNURBSFPrintZTK(FILE *fp, const zNURBS *nurbs)
{
  int i;

  _ZTKPrpKeyFPrint( fp, (void*)nurbs, __ztk_prp_nurbs );
  for( i=0; i<zNURBSCPNum(nurbs); i++ ){
    fprintf( fp, "%s: %d %.12g ", ZTK_KEY_ZM_NURBS_CP, i, zNURBSWeight(nurbs,i) );
    zVecFPrint( fp, zNURBSCP(nurbs,i) );
  }
}

/* B-spline */

/* compute a vector on a B-spline curve. */
zVec zBSplineVec(const zBSpline *bspline, double t, zVec v)
{
  int s, i;
  double b;

  zVecZero( v );
  s = zBSplineParamSeg( &bspline->param, t );
  for( i=s-bspline->param.order; i<=s; i++ ){
    b = zBSplineParamBasis(&bspline->param,t,i,bspline->param.order,s);
    zVecCatNCDRC( v, b, zBSplineCP(bspline,i) );
  }
  return v;
}

/* compute the derivative a B-spline curve. */
zVec zBSplineVecDiff(const zBSpline *bspline, double t, int diff, zVec v)
{
  int s, i;
  double b;

  if( diff == 0 )
    return zBSplineVec( bspline, t, v );
  zVecZero( v );
  if( diff > bspline->param.order + 1 || diff < 0 ) return v;

  s = zBSplineParamSeg( &bspline->param, t );
  for( i=s-bspline->param.order; i<=s; i++ ){
    b = zBSplineParamBasisDiff( &bspline->param, t, i, bspline->param.order, s, diff );
    zVecCatNCDRC( v, b, zBSplineCP(bspline,i) );
  }
  return v;
}
