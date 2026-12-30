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

/* insertion and deletion of a knot
 *
 * Suppose that r is the index of a knot t, p is the order, P_i is the control points with t, and Q_i is
 * those without it. Then,
 *  P_i = Q_i for i<r-p,  P_i = Q_{i-1} for i>=r,  P_i = (1-a_i) Q_{i-1} + a_i Q_i for r-p<=i<r,
 * where a_i is the ratio of t between the i-th and the (i+p+1)-th knots, including t itself.
 * W. Boehm, Inserting new knots into B-spline curves, Computer-Aided Design, Vol. 12, No. 4, pp. 199-201,
 * 1980.
 */

/* ratio to divide two adjacent control points internally with respect to the r-th knot. */
static double _zBSplineParamKnotRatio(const zBSplineParam *param, int r, int i)
{
  double d;

  d = zBSplineParamKnot(param,i+param->order+1) - zBSplineParamKnot(param,i);
  return d > 0 ? ( zBSplineParamKnot(param,r) - zBSplineParamKnot(param,i) ) / d : 0;
}

/* the i-th component of the vector orthogonal to all the control points without the r-th knot, along which
 * the residual of the least squares method to delete the knot lies. */
static double _zBSplineParamKnotNull(const zBSplineParam *param, int r, int i)
{
  int j;
  double v = 1;

  for( j=r-param->order; j<i; j++ ) v *= -_zBSplineParamKnotRatio( param, r, j );
  for( j=i+1; j<r; j++ ) v *= 1 - _zBSplineParamKnotRatio( param, r, j );
  return v;
}

/* insert a knot to a B-spline parameter. */
int zBSplineParamInsertKnot(zBSplineParam *param, double t, double *cp, int num, int dim)
{
  zVec knot;
  int r, i, j, nc, size, count;
  double a, *p;

  if( !( t >= zBSplineParamKnotS(param) && t <= zBSplineParamKnotE(param) ) ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_KNOT, t, zBSplineParamKnotS(param), zBSplineParamKnotE(param) );
    return -1;
  }
  for( count=0, i=0; i<zBSplineParamKnotNum(param); i++ )
    if( zBSplineParamKnot(param,i) == t ) count++;
  if( count >= ( param->order > 0 ? param->order : 1 ) ){
    ZRUNERROR( ZM_ERR_NURBS_KNOT_MULTIPLICITY, t, param->order );
    return -1;
  }
  if( !( knot = zVecAlloc( zBSplineParamKnotNum(param) + 1 ) ) ) return -1;
  nc = zBSplineParamCPNum( param );
  size = num * dim;
  r = zBSplineParamSeg( param, t ) + 1;
  for( i=0; i<r; i++ ) zVecElemNC(knot,i) = zBSplineParamKnot(param,i);
  zVecElemNC(knot,r) = t;
  for( ; i<zBSplineParamKnotNum(param); i++ ) zVecElemNC(knot,i+1) = zBSplineParamKnot(param,i);
  zVecFree( param->knot );
  param->knot = knot;
  memmove( cp + r*size, cp + (r-1)*size, sizeof(double)*(nc-r+1)*size );
  for( i=r-1; i>=r-param->order; i-- ){
    a = _zBSplineParamKnotRatio( param, r, i );
    for( p=cp+i*size, j=0; j<size; j++, p++ )
      *p = *(p-size) + a * ( *p - *(p-size) );
  }
  return r;
}

/* delete the r-th knot by the least squares method. The control points to be replaced are stored in q, and
 * the largest residual in e. All the values are taken from those of a control point that does not change, so
 * that common weights are exactly kept. */
static void _zBSplineParamDeleteKnotLS(const zBSplineParam *param, int r, const double *cp, int size, double *q, double *e)
{
  int i, j, s, m;
  double a, v, vmax = 0, norm = 0, res, prev;
  const double *ref;

  if( param->order == 0 ){
    for( j=0; j<size; j++ ) e[j] = cp[(r-1)*size+j] - cp[r*size+j];
    return;
  }
  s = r - param->order; /* the first of the control points to be replaced */
  for( m=r-1, i=r-1; i>=s; i-- ){
    v = _zBSplineParamKnotNull( param, r, i );
    norm += v * v;
    if( fabs(v) > vmax ) vmax = fabs(v);
    if( _zBSplineParamKnotRatio( param, r, i ) < 0.5 ) m = i;
  }
  ref = cp + (s-1)*size;
  for( j=0; j<size; j++ ){
    for( res=0, i=s; i<r; i++ )
      res += _zBSplineParamKnotNull( param, r, i ) * ( cp[i*size+j] - ref[j] );
    res -= _zBSplineParamKnotNull( param, r, r-1 ) * _zBSplineParamKnotRatio( param, r, r-1 ) * ( cp[r*size+j] - ref[j] );
    res /= norm;
    e[j] = res * vmax;
    /* The equations are solved from the both sides toward the m-th for numerical stability. */
    for( prev=0, i=s; i<m; i++ ){
      a = _zBSplineParamKnotRatio( param, r, i );
      prev = ( cp[i*size+j] - ref[j] - res * _zBSplineParamKnotNull( param, r, i ) - ( 1 - a ) * prev ) / a;
      q[(i-s)*size+j] = ref[j] + prev;
    }
    for( prev=cp[r*size+j]-ref[j], i=r-1; i>m; i-- ){
      a = _zBSplineParamKnotRatio( param, r, i );
      prev = ( cp[i*size+j] - ref[j] - res * _zBSplineParamKnotNull( param, r, i ) - a * prev ) / ( 1 - a );
      q[(i-1-s)*size+j] = ref[j] + prev;
    }
  }
}

/* distance of the largest residual e from a control point cp. */
static double _zBSplineParamDeleteKnotDist(const double *e, const double *cp, int dim)
{
  int i;
  double d, dist = 0;

  for( i=0; i<dim-1; i++ ){
    d = e[i] - e[dim-1] * cp[i] / cp[dim-1];
    dist += d * d;
  }
  return sqrt( dist );
}

/* upper bound of the deviation caused by deletion of the r-th knot. The difference of a point multiplied
 * by the weight is a convex combination of the residuals, and the point after the deletion is that of the
 * control points around it. It returns HUGE_VAL if a weight is not positive. */
static double _zBSplineParamDeleteKnotError(const zBSplineParam *param, int r, const double *cp, int num, int dim, const double *q, const double *e)
{
  int i, j, k, i1, i2;
  double d, w_min = HUGE_VAL, err = 0;
  const double *p;
  bool is_replaced;

  if( ( i1 = r - 2*param->order - 1 ) < 0 ) i1 = 0;
  if( ( i2 = r + param->order ) >= zBSplineParamCPNum(param) ) i2 = zBSplineParamCPNum(param) - 1;
  for( i=i1; i<=i2; i++ ){
    is_replaced = i >= r - param->order && i < r;
    for( j=0; j<num; j++ ){
      p = cp + ( i*num + j )*dim;
      if( p[dim-1] <= 0 ) return HUGE_VAL;
      if( p[dim-1] < w_min ) w_min = p[dim-1];
      if( is_replaced ){
        if( i == r-1 ) continue; /* to be deleted */
        p = q + ( ( i - r + param->order )*num + j )*dim;
        if( p[dim-1] <= 0 ) return HUGE_VAL;
      }
      for( k=0; k<num; k++ )
        if( ( d = _zBSplineParamDeleteKnotDist( e + k*dim, p, dim ) ) > err ) err = d;
    }
  }
  return err / w_min;
}

/* delete a knot from a B-spline parameter. */
bool zBSplineParamDeleteKnot(zBSplineParam *param, int i, double *cp, int num, int dim, double tol)
{
  zVec knot;
  double *q, *e, err;
  int j, nc, size, num_q;
  bool ret = false;

  nc = zBSplineParamCPNum( param );
  if( i <= param->order || i >= nc ){
    ZRUNERROR( ZM_ERR_NURBS_INVALID_KNOT_ID, i, param->order+1, nc-1 );
    return false;
  }
  size = num * dim;
  knot = zVecAlloc( zBSplineParamKnotNum(param) - 1 );
  num_q = param->order > 1 ? param->order - 1 : 0; /* number of control points to be replaced */
  q = zAlloc( double, ( num_q + 1 ) * size );
  if( !knot || !q ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  e = q + num_q * size;
  _zBSplineParamDeleteKnotLS( param, i, cp, size, q, e );
  err = _zBSplineParamDeleteKnotError( param, i, cp, num, dim, q, e );
  if( !( err <= tol ) || err == HUGE_VAL ) goto TERMINATE;
  if( num_q > 0 ) memcpy( cp + (i-param->order)*size, q, sizeof(double)*num_q*size );
  memmove( cp + (i-1)*size, cp + i*size, sizeof(double)*(nc-i)*size );
  for( j=0; j<i; j++ ) zVecElemNC(knot,j) = zBSplineParamKnot(param,j);
  for( ; j<zVecSizeNC(knot); j++ ) zVecElemNC(knot,j) = zBSplineParamKnot(param,j+1);
  zSwap( zVec, param->knot, knot );
  ret = true;

 TERMINATE:
  zVecFree( knot );
  free( q );
  return ret;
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

/* copy control points of a NURBS curve multiplied by the weights and the weights to an array, where a
 * vacancy for a control point is put at the end. */
static double *_zNURBSCPToArray(const zNURBS *nurbs, int dim)
{
  double *array, *p;
  int i, j;

  if( !( array = zAlloc( double, ( zNURBSCPNum(nurbs) + 1 )*( dim + 1 ) ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( p=array, i=0; i<zNURBSCPNum(nurbs); i++ ){
    for( j=0; j<dim; j++ )
      *p++ = zNURBSWeight(nurbs,i) * zVecElemNC(zNURBSCP(nurbs,i),j);
    *p++ = zNURBSWeight(nurbs,i);
  }
  return array;
}

/* copy control points from the i1-th to the i2-th in an array back to a NURBS curve. */
static void _zNURBSCPFromArray(zNURBS *nurbs, const double *array, int dim, int i1, int i2)
{
  const double *p;
  int i, j;

  for( i=i1; i<=i2; i++ ){
    p = array + i*( dim + 1 );
    for( j=0; j<dim; j++ )
      zVecSetElemNC( zNURBSCP(nurbs,i), j, p[j] / p[dim] );
    zNURBSSetWeight( nurbs, i, p[dim] );
  }
}

/* insert a knot to a NURBS curve. */
int zNURBSInsertKnot(zNURBS *nurbs, double t)
{
  zNURBSCPCell cell;
  double *array;
  int dim, r = -1;

  dim = zVecSizeNC( zNURBSCP(nurbs,0) );
  if( zArraySize(&nurbs->cparray) == zArrayCapacity(&nurbs->cparray) ){
    zArrayRealloc( &nurbs->cparray, zNURBSCPCell, zArrayCapacity(&nurbs->cparray) + 1 );
    if( zArraySize(&nurbs->cparray) == zArrayCapacity(&nurbs->cparray) ) return -1;
  }
  cell.w = 0;
  cell.cp = zVecAlloc( dim );
  array = _zNURBSCPToArray( nurbs, dim );
  if( !cell.cp || !array ||
      ( r = zBSplineParamInsertKnot( &nurbs->param, t, array, 1, dim+1 ) ) < 0 ){
    zVecFree( cell.cp );
  } else{
    zArrayInsert( &nurbs->cparray, zNURBSCPCell, r-1, &cell );
    _zNURBSCPFromArray( nurbs, array, dim, nurbs->param.order > 0 ? r - nurbs->param.order : r-1, r-1 );
  }
  free( array );
  return r;
}

/* delete a knot from a NURBS curve. */
bool zNURBSDeleteKnot(zNURBS *nurbs, int i, double tol)
{
  double *array;
  int dim;
  bool ret;

  dim = zVecSizeNC( zNURBSCP(nurbs,0) );
  if( !( array = _zNURBSCPToArray( nurbs, dim ) ) ) return false;
  if( ( ret = zBSplineParamDeleteKnot( &nurbs->param, i, array, 1, dim+1, tol ) ) ){
    zVecFree( zNURBSCP(nurbs,i-1) );
    zArrayDelete( &nurbs->cparray, zNURBSCPCell, i-1 );
    _zNURBSCPFromArray( nurbs, array, dim, i - nurbs->param.order, i-2 );
  }
  free( array );
  return ret;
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
