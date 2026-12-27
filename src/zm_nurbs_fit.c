/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_nurbs_fit - fitting of NURBS curve.
 */

#include <zm/zm_nurbs.h>
#include <zm/zm_le.h>

/* The sum of the squared distances is minimized by Levenberg-Marquardt's method, where the parameters
 * of the points are eliminated from the normal equation, since each of them affects only one point.
 * The control points and the logarithms of the weights are arranged alternately, so that the reduced
 * equation has a symmetric band matrix because of the local support of the basis functions. The interior
 * knots of a curve are also inserted between the control points, which widens the band. */

#define ZM_NURBS_FIT_DAMP_INIT  ( 1.0e-3 )  /* initial damping coefficient */
#define ZM_NURBS_FIT_DAMP_MIN   ( 1.0e-12 ) /* minimum damping coefficient */
#define ZM_NURBS_FIT_DAMP_MAX   ( 1.0e12 )  /* damping coefficient to give up decreasing the error */
#define ZM_NURBS_FIT_DAMP_RATIO ( 10.0 )    /* rate to increase and decrease the damping coefficient */
#define ZM_NURBS_FIT_DIAG_MIN   ( 1.0e-2 )  /* ratio of the minimum diagonal component to be damped to the maximum */
#define ZM_NURBS_FIT_RIDGE_INIT ( 1.0e-10 ) /* initial coefficient to connect control points for a singular equation */
#define ZM_NURBS_FIT_KNOT_SPAN_MIN   ( 1.0e-3 ) /* ratio of the minimum span of order+1 knots to the average interval */
#define ZM_NURBS_FIT_WEIGHT_STEP_MAX ( 1.0 ) /* maximum step of the logarithm of a weight */

/* initialize a NURBS fitter. */
zNURBSFitter *zNURBSFitterInit(zNURBSFitter *fitter)
{
  fitter->param_num = 0;
  zBSplineParamInit( &fitter->param[0] );
  zBSplineParamInit( &fitter->param[1] );
  fitter->dim = fitter->cp_num = fitter->point_num = 0;
  fitter->cp = fitter->weight = fitter->point = fitter->t = NULL;
  fitter->cp_is_fixed = fitter->_t_is_fixed = NULL;
  fitter->_basis_num = fitter->_band = 0;
  fitter->_cp_prev = fitter->_weight_prev = fitter->_t_prev = fitter->_knot_prev = NULL;
  fitter->_index = NULL;
  fitter->_basis = fitter->_err = fitter->_tan = fitter->_proj = fitter->_arm = fitter->_proj_arm = NULL;
  fitter->_knot_diff = fitter->_knot_tan = NULL;
  fitter->_den = 0;
  fitter->_b[0] = fitter->_b[1] = fitter->_db[0] = fitter->_db[1] = NULL;
  return fitter;
}

/* allocate a NURBS fitter. */
zNURBSFitter *zNURBSFitterAlloc(zNURBSFitter *fitter, const zBSplineParam *param1, const zBSplineParam *param2, int dim, int point_num)
{
  int i, param_num;
  bool result;

  zNURBSFitterInit( fitter );
  if( dim < 1 || point_num < 1 ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_INVALID_SIZE, dim, point_num );
    return NULL;
  }
  fitter->param_num = param_num = param2 ? 2 : 1;
  if( !zBSplineParamClone( param1, &fitter->param[0] ) ||
      ( param2 && !zBSplineParamClone( param2, &fitter->param[1] ) ) ){
    zNURBSFitterFree( fitter );
    return NULL;
  }
  fitter->dim = dim;
  fitter->point_num = point_num;
  for( fitter->cp_num=1, fitter->_basis_num=1, fitter->_band=0, i=0; i<param_num; i++ ){
    fitter->_band = fitter->_band * zBSplineParamCPNum(&fitter->param[i]) + fitter->param[i].order;
    fitter->cp_num *= zBSplineParamCPNum(&fitter->param[i]);
    fitter->_basis_num *= fitter->param[i].order + 1;
  }
  fitter->_band++;
  result = ( fitter->cp = zAlloc( double, fitter->cp_num * dim ) ) &&
           ( fitter->cp_is_fixed = zAlloc( bool, fitter->cp_num ) ) &&
           ( fitter->weight = zAlloc( double, fitter->cp_num ) ) &&
           ( fitter->point = zAlloc( double, point_num * dim ) ) &&
           ( fitter->t = zAlloc( double, point_num * param_num ) ) &&
           ( fitter->_t_is_fixed = zAlloc( bool, point_num * param_num ) ) &&
           ( fitter->_cp_prev = zAlloc( double, fitter->cp_num * dim ) ) &&
           ( fitter->_weight_prev = zAlloc( double, fitter->cp_num ) ) &&
           ( fitter->_t_prev = zAlloc( double, point_num * param_num ) ) &&
           ( fitter->_index = zAlloc( int, fitter->_basis_num ) ) &&
           ( fitter->_basis = zAlloc( double, fitter->_basis_num ) ) &&
           ( fitter->_err = zAlloc( double, dim ) ) &&
           ( fitter->_tan = zAlloc( double, param_num * dim ) ) &&
           ( fitter->_proj = zAlloc( double, dim * dim ) ) &&
           ( fitter->_arm = zAlloc( double, fitter->_basis_num * dim ) ) &&
           ( fitter->_proj_arm = zAlloc( double, fitter->_basis_num * dim ) );
  if( result && param_num == 1 && fitter->param[0].order > 0 )
    result = ( fitter->_knot_prev = zAlloc( double, zBSplineParamKnotNum(&fitter->param[0]) ) ) &&
             ( fitter->_knot_diff = zAlloc( double, 2 * fitter->param[0].order * fitter->_basis_num ) ) &&
             ( fitter->_knot_tan = zAlloc( double, 2 * fitter->param[0].order * dim ) );
  for( i=0; result && i<param_num; i++ )
    result = ( fitter->_b[i] = zAlloc( double, fitter->param[i].order + 1 ) ) &&
             ( fitter->_db[i] = zAlloc( double, fitter->param[i].order + 1 ) );
  if( !result ){
    ZALLOCERROR();
    zNURBSFitterFree( fitter );
    return NULL;
  }
  for( i=0; i<fitter->cp_num; i++ ) fitter->weight[i] = 1;
  return fitter;
}

/* free a NURBS fitter. */
void zNURBSFitterFree(zNURBSFitter *fitter)
{
  int i;

  zFree( fitter->cp );
  zFree( fitter->cp_is_fixed );
  zFree( fitter->weight );
  zFree( fitter->point );
  zFree( fitter->t );
  zFree( fitter->_t_is_fixed );
  zFree( fitter->_cp_prev );
  zFree( fitter->_weight_prev );
  zFree( fitter->_t_prev );
  zFree( fitter->_knot_prev );
  zFree( fitter->_index );
  zFree( fitter->_basis );
  zFree( fitter->_err );
  zFree( fitter->_tan );
  zFree( fitter->_proj );
  zFree( fitter->_arm );
  zFree( fitter->_proj_arm );
  zFree( fitter->_knot_diff );
  zFree( fitter->_knot_tan );
  for( i=0; i<2; i++ ){
    zFree( fitter->_b[i] );
    zFree( fitter->_db[i] );
    zBSplineParamFree( &fitter->param[i] );
  }
  zNURBSFitterInit( fitter );
}

#define _zNURBSFitTan(fitter,i)   ( (fitter)->_tan + (i) * (fitter)->dim )

/* compute the rational basis functions, the error and the tangent vectors at the i-th point. The tangent
 * vectors for the fixed parameters are zero. */
static void _zNURBSFitEvalPoint(zNURBSFitter *fitter, int i, bool with_tan)
{
  int seg[2], n1, n2, j, k, l, m, o2;
  double den, dden[2], b, *tan;

  for( j=0; j<fitter->param_num; j++ )
    seg[j] = zBSplineParamBasisAll( &fitter->param[j], zNURBSFitterParam(fitter,i)[j], fitter->_b[j], with_tan ? fitter->_db[j] : NULL );
  n1 = fitter->param[0].order + 1;
  n2 = fitter->param_num == 1 ? 1 : fitter->param[1].order + 1;
  o2 = fitter->param_num == 1 ? 1 : zBSplineParamCPNum(&fitter->param[1]);
  zRawVecZero( fitter->_err, fitter->dim );
  zRawVecZero( fitter->_tan, fitter->param_num * fitter->dim );
  for( den=dden[0]=dden[1]=0, m=0, j=0; j<n1; j++ )
    for( k=0; k<n2; k++, m++ ){
      fitter->_index[m] = ( seg[0] - n1 + 1 + j ) * o2 + ( fitter->param_num == 1 ? 0 : seg[1] - n2 + 1 + k );
      b = fitter->weight[fitter->_index[m]];
      fitter->_basis[m] = b * fitter->_b[0][j] * ( fitter->param_num == 1 ? 1 : fitter->_b[1][k] );
      den += fitter->_basis[m];
      zRawVecCatDRC( fitter->_err, fitter->_basis[m], zNURBSFitterCP(fitter,fitter->_index[m]), fitter->dim );
      if( !with_tan ) continue;
      for( l=0; l<fitter->param_num; l++ ){
        if( fitter->_t_is_fixed[i*fitter->param_num+l] ) continue;
        b = fitter->weight[fitter->_index[m]] * ( l == 0 ? fitter->_db[0][j] : fitter->_b[0][j] );
        if( fitter->param_num == 2 ) b *= l == 0 ? fitter->_b[1][k] : fitter->_db[1][k];
        dden[l] += b;
        zRawVecCatDRC( _zNURBSFitTan(fitter,l), b, zNURBSFitterCP(fitter,fitter->_index[m]), fitter->dim );
      }
    }
  fitter->_den = den;
  for( m=0; m<fitter->_basis_num; m++ ) fitter->_basis[m] /= den;
  for( j=0; j<fitter->dim; j++ ){
    fitter->_err[j] /= den;
    for( l=0; l<fitter->param_num; l++ ){
      tan = _zNURBSFitTan(fitter,l);
      tan[j] = ( tan[j] - dden[l] * fitter->_err[j] ) / den;
    }
    fitter->_err[j] -= zNURBSFitterPoint(fitter,i)[j];
  }
}

/* check if all the parameters of the points are in the range of the knots. */
static bool _zNURBSFitCheckParam(const zNURBSFitter *fitter)
{
  int i, j;
  double t, ts, te;

  for( i=0; i<fitter->point_num; i++ )
    for( j=0; j<fitter->param_num; j++ ){
      t = zNURBSFitterParam(fitter,i)[j];
      ts = zBSplineParamKnotS(&fitter->param[j]);
      te = zBSplineParamKnotE(&fitter->param[j]);
      if( !( t >= ts && t <= te ) ){
        ZRUNERROR( ZM_ERR_NURBS_FIT_INVALID_PARAM, t, ts, te );
        return false;
      }
    }
  return true;
}

/* choose the parameters of the points to be fixed, which are those initially at the ends of the range, or all
 * unless ZM_NURBS_FIT_PARAM is specified. */
static void _zNURBSFitInitParam(zNURBSFitter *fitter, int flag)
{
  int i, j;
  double t;

  for( i=0; i<fitter->point_num; i++ )
    for( j=0; j<fitter->param_num; j++ ){
      t = zNURBSFitterParam(fitter,i)[j];
      fitter->_t_is_fixed[i*fitter->param_num+j] = !( flag & ZM_NURBS_FIT_PARAM ) ||
        t == zBSplineParamKnotS(&fitter->param[j]) || t == zBSplineParamKnotE(&fitter->param[j]);
    }
}

/* sum of the squared distances */
static double _zNURBSFitEval(zNURBSFitter *fitter)
{
  int i;
  double sum = 0;

  for( i=0; i<fitter->point_num; i++ ){
    _zNURBSFitEvalPoint( fitter, i, false );
    sum += zRawVecSqrNorm( fitter->_err, fitter->dim );
  }
  return sum;
}

/* sum of the squared distances of a NURBS fitter. */
double zNURBSFitterEval(zNURBSFitter *fitter)
{
  return _zNURBSFitCheckParam( fitter ) ? _zNURBSFitEval( fitter ) : HUGE_VAL;
}

/* inverse of the damped coefficient matrix about the parameters of a point, which consists of the
 * components (0,0), (0,1) and (1,1) stored in minv in this order. */
static void _zNURBSFitTanInv(const zNURBSFitter *fitter, double damp, double minv[3])
{
  double m00, m01 = 0, m11 = 1, det;

  /* a tangent vector is zero if the parameter is fixed or at a cusp, where the parameter is not updated. */
  if( ( m00 = ( 1 + damp ) * zRawVecSqrNorm( _zNURBSFitTan(fitter,0), fitter->dim ) ) == 0 ) m00 = 1;
  if( fitter->param_num == 2 ){
    m01 = zRawVecInnerProd( _zNURBSFitTan(fitter,0), _zNURBSFitTan(fitter,1), fitter->dim );
    if( ( m11 = ( 1 + damp ) * zRawVecSqrNorm( _zNURBSFitTan(fitter,1), fitter->dim ) ) == 0 ) m11 = 1;
  }
  det = m00 * m11 - m01 * m01;
  minv[0] = m11 / det;
  minv[1] =-m01 / det;
  minv[2] = m00 / det;
}

/* projection matrix to eliminate the parameters of a point */
static void _zNURBSFitProj(zNURBSFitter *fitter, double damp)
{
  int i, j;
  double minv[3], *t1, *t2, *p;

  _zNURBSFitTanInv( fitter, damp, minv );
  t1 = _zNURBSFitTan(fitter,0);
  t2 = _zNURBSFitTan(fitter,1);
  for( p=fitter->_proj, i=0; i<fitter->dim; i++ )
    for( j=0; j<fitter->dim; j++, p++ ){
      *p = ( i == j ? 1 : 0 ) - minv[0] * t1[i] * t1[j];
      if( fitter->param_num == 2 )
        *p -= minv[1] * ( t1[i] * t2[j] + t2[i] * t1[j] ) + minv[2] * t2[i] * t2[j];
    }
}

/* control points relative to the i-th point on the curve/surface, which are proportional to the
 * derivatives of the point with respect to the logarithms of the weights. */
static void _zNURBSFitArm(zNURBSFitter *fitter, int i)
{
  int j, k;

  for( j=0; j<fitter->_basis_num; j++ )
    for( k=0; k<fitter->dim; k++ )
      fitter->_arm[j*fitter->dim+k] = zNURBSFitterCP(fitter,fitter->_index[j])[k] - ( zNURBSFitterPoint(fitter,i)[k] + fitter->_err[k] );
}

/* number of the knots which affect a point */
#define _zNURBSFitKnotNum(fitter) ( 2 * (fitter)->param[0].order )
/* index of the k-th knot out of those which affect the last evaluated point */
#define _zNURBSFitKnotIndex(fitter,k) ( (fitter)->_index[0] + 1 + (k) )
/* check if the k-th knot is an interior knot to be optimized. */
#define _zNURBSFitKnotIsInterior(fitter,k) ( (k) > (fitter)->param[0].order && (k) < (fitter)->cp_num )
/* index of the variable that corresponds to the k-th knot, which is coupled with the (k-1)-th control point */
#define _zNURBSFitKnotVar(k,unit) ( (k) * (unit) - 1 )

/* derivatives of the i-th point on the curve with respect to the knots. It has to be called after
 * _zNURBSFitArm(). */
static void _zNURBSFitKnotTan(zNURBSFitter *fitter, int i)
{
  int j, k;
  double *diff, *kt;

  zBSplineParamBasisKnotDiff( &fitter->param[0], fitter->t[i], fitter->_knot_diff );
  zRawVecZero( fitter->_knot_tan, _zNURBSFitKnotNum(fitter) * fitter->dim );
  for( diff=fitter->_knot_diff, kt=fitter->_knot_tan, k=0; k<_zNURBSFitKnotNum(fitter); k++, kt+=fitter->dim )
    for( j=0; j<fitter->_basis_num; j++, diff++ )
      zRawVecCatDRC( kt, *diff * fitter->weight[fitter->_index[j]] / fitter->_den, fitter->_arm+j*fitter->dim, fitter->dim );
}

/* add a value to a component of a symmetric band matrix. */
#define _zNURBSFitAddBand(h,i,j,v) do{\
  if( (i) <= (j) ) zMatElemNC(h,i,(j)-(i)) += (v);\
  else             zMatElemNC(h,j,(i)-(j)) += (v);\
} while(0)

/* add the components with respect to the knots at a point to the normal equation h x = g. */
static void _zNURBSFitAddPointKnot(zNURBSFitter *fitter, int flag, int unit, zMat h, zVec g)
{
  int i, j, k, l, var, var2;
  double *kt, *pk, b;

  pk = fitter->_proj_arm; /* reused */
  for( k=0; k<_zNURBSFitKnotNum(fitter); k++ ){
    i = _zNURBSFitKnotIndex(fitter,k);
    if( !_zNURBSFitKnotIsInterior(fitter,i) ) continue;
    var = _zNURBSFitKnotVar(i,unit);
    kt = fitter->_knot_tan + k * fitter->dim;
    zRawVecZero( pk, fitter->dim );
    for( l=0; l<fitter->dim; l++ )
      zRawVecCatDRC( pk, kt[l], fitter->_proj+l*fitter->dim, fitter->dim );
    zVecElemNC(g,var) -= zRawVecInnerProd( pk, fitter->_err, fitter->dim );
    for( j=0; j<fitter->_basis_num; j++ ){
      var2 = fitter->_index[j] * unit;
      for( l=0; l<fitter->dim; l++ )
        _zNURBSFitAddBand( h, var, var2+l, fitter->_basis[j] * pk[l] );
      if( flag & ZM_NURBS_FIT_WEIGHT ){
        b = fitter->_basis[j] * zRawVecInnerProd( pk, fitter->_arm+j*fitter->dim, fitter->dim );
        _zNURBSFitAddBand( h, var, var2+fitter->dim, b );
      }
    }
    for( j=k; j<_zNURBSFitKnotNum(fitter); j++ ){
      if( !_zNURBSFitKnotIsInterior(fitter,_zNURBSFitKnotIndex(fitter,j)) ) continue;
      var2 = _zNURBSFitKnotVar(_zNURBSFitKnotIndex(fitter,j),unit);
      zMatElemNC(h,var,var2-var) += zRawVecInnerProd( pk, fitter->_knot_tan+j*fitter->dim, fitter->dim );
    }
  }
}

/* add the i-th point to the normal equation h x = g. unit is the number of variables for a control point. */
static void _zNURBSFitAddPoint(zNURBSFitter *fitter, int i, int flag, int unit, double damp, zMat h, zVec g)
{
  int j1, j2, k, l, n, dim;
  double *hp, *gp, *pa, b;

  dim = fitter->dim;
  n = dim + ( flag & ZM_NURBS_FIT_WEIGHT ? 1 : 0 );
  _zNURBSFitEvalPoint( fitter, i, true );
  _zNURBSFitProj( fitter, damp );
  if( flag & ( ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_KNOT ) ) _zNURBSFitArm( fitter, i );
  if( flag & ZM_NURBS_FIT_WEIGHT ){
    zRawVecZero( fitter->_proj_arm, fitter->_basis_num * dim );
    for( j1=0; j1<fitter->_basis_num; j1++ )
      for( k=0; k<dim; k++ )
        zRawVecCatDRC( fitter->_proj_arm+j1*dim, fitter->_arm[j1*dim+k], fitter->_proj+k*dim, dim );
  }
  for( j1=0; j1<fitter->_basis_num; j1++ ){
    pa = fitter->_proj_arm + j1*dim;
    gp = zVecBufNC(g) + fitter->_index[j1] * unit;
    for( k=0; k<dim; k++ ){
      for( l=0; l<dim; l++ ) gp[l] -= fitter->_basis[j1] * fitter->_proj[k*dim+l] * fitter->_err[k];
      if( flag & ZM_NURBS_FIT_WEIGHT ) gp[dim] -= fitter->_basis[j1] * pa[k] * fitter->_err[k];
    }
    for( j2=j1; j2<fitter->_basis_num; j2++ ){
      b = fitter->_basis[j1] * fitter->_basis[j2];
      for( k=0; k<n; k++ ){
        /* hp[l] corresponds to the k-th variable of the former and the l-th variable of the latter */
        hp = zMatRowBufNC(h,fitter->_index[j1]*unit+k) + ( fitter->_index[j2] - fitter->_index[j1] ) * unit - k;
        if( k < dim ){
          for( l=( j1 == j2 ? k : 0 ); l<dim; l++ ) hp[l] += b * fitter->_proj[k*dim+l];
          if( flag & ZM_NURBS_FIT_WEIGHT ) hp[dim] += b * fitter->_proj_arm[j2*dim+k];
        } else{
          if( j1 != j2 )
            for( l=0; l<dim; l++ ) hp[l] += b * pa[l];
          for( l=0; l<dim; l++ ) hp[dim] += b * pa[l] * fitter->_arm[j2*dim+l];
        }
      }
    }
  }
  if( flag & ZM_NURBS_FIT_KNOT ){
    _zNURBSFitKnotTan( fitter, i );
    _zNURBSFitAddPointKnot( fitter, flag, unit, h, g );
  }
}

/* damp the diagonal components of the normal equation in proportion to themselves, where they are bounded
 * below relatively to the maximum value for each of the control points, the weights and the knots. */
static void _zNURBSFitDamp(int dim, int unit, double damp, zMat h)
{
  int i, k;
  double dmax[3] = { 0, 0, 0 }, *d;

  for( i=0; i<zMatRowSizeNC(h); i++ ){
    k = i % unit < dim ? 0 : i % unit - dim + 1;
    dmax[k] = zMax( dmax[k], zMatElemNC(h,i,0) );
  }
  for( i=0; i<zMatRowSizeNC(h); i++ ){
    k = i % unit < dim ? 0 : i % unit - dim + 1;
    d = zMatRowBufNC(h,i);
    d[0] = dmax[k] == 0 ? 1 : d[0] + damp * zMax( d[0], ZM_NURBS_FIT_DIAG_MIN * dmax[k] );
  }
}

/* exclude the i-th variable from a linear equation with a symmetric band matrix by replacing the i-th row
 * and column for those of the identity matrix. */
static void _zNURBSFitFix(zMat h, int i)
{
  int k;

  zMatSetElemNC( h, i, 0, 1 );
  for( k=1; k<zMatColSizeNC(h); k++ ){
    zMatSetElemNC( h, i, k, 0 );
    if( k <= i ) zMatSetElemNC( h, i-k, k, 0 );
  }
}

/* correct a step of the knots, so that the knots do not get out of order and are not duplicated more than the
 * order. The knots that pass each other are put together at the average position. */
static void _zNURBSFitCorrectKnotStep(zNURBSFitter *fitter, int unit, zVec x)
{
  int i, j, p, n;
  double *u, s, span, ts, te;
#define _x(i) zVecElemNC( x, _zNURBSFitKnotVar(i,unit) )

  p = fitter->param[0].order;
  n = fitter->cp_num;
  u = zVecBufNC(fitter->param[0].knot);
  ts = u[p];
  te = u[n];
  span = ZM_NURBS_FIT_KNOT_SPAN_MIN * ( te - ts ) / ( n - p );
  for( i=p+1; i<n; i++ ){
    _x(i) = zLimit( u[i] + _x(i), ts + span, te - span );
    for( s=_x(i), j=i-1; j>p && _x(j)*(i-j)>s; j-- ) s += _x(j);
    for( s/=i-j, j++; j<=i; j++ ) _x(j) = s;
  }
  for( i=p+1; i<n; i++ ){
    s = i > 2 * p ? _x(i-p) + span : ts + span;
    if( i > p + 1 ) s = zMax( s, _x(i-1) );
    _x(i) = zMax( _x(i), s );
  }
  for( i=n-1; i>p; i-- ){
    s = i + p < n ? _x(i+p) - span : te - span;
    if( i < n - 1 ) s = zMin( s, _x(i+1) );
    _x(i) = zMin( _x(i), s );
  }
  for( i=p+1; i<n; i++ ) _x(i) -= u[i];
#undef _x
}

/* update the parameters of the i-th point according to the step x of the other variables. */
static void _zNURBSFitUpdateParam(zNURBSFitter *fitter, int i, int flag, int unit, double damp, const zVec x)
{
  int j, k;
  double minv[3], f[2] = { 0, 0 }, dt[2], *xp;

  _zNURBSFitEvalPoint( fitter, i, true );
  if( flag & ( ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_KNOT ) ) _zNURBSFitArm( fitter, i );
  if( flag & ZM_NURBS_FIT_KNOT ) _zNURBSFitKnotTan( fitter, i );
  for( j=0; j<fitter->_basis_num; j++ ){
    xp = zVecBufNC(x) + fitter->_index[j] * unit;
    zRawVecCatDRC( fitter->_err, fitter->_basis[j], xp, fitter->dim );
    if( flag & ZM_NURBS_FIT_WEIGHT )
      zRawVecCatDRC( fitter->_err, fitter->_basis[j] * xp[fitter->dim], fitter->_arm+j*fitter->dim, fitter->dim );
  }
  if( flag & ZM_NURBS_FIT_KNOT )
    for( j=0; j<_zNURBSFitKnotNum(fitter); j++ ){
      k = _zNURBSFitKnotIndex(fitter,j);
      if( _zNURBSFitKnotIsInterior(fitter,k) )
        zRawVecCatDRC( fitter->_err, zVecElemNC(x,_zNURBSFitKnotVar(k,unit)), fitter->_knot_tan+j*fitter->dim, fitter->dim );
    }
  _zNURBSFitTanInv( fitter, damp, minv );
  for( j=0; j<fitter->param_num; j++ )
    f[j] = -zRawVecInnerProd( _zNURBSFitTan(fitter,j), fitter->_err, fitter->dim );
  dt[0] = minv[0] * f[0] + minv[1] * f[1];
  dt[1] = minv[1] * f[0] + minv[2] * f[1];
  for( j=0; j<fitter->param_num; j++ )
    if( !fitter->_t_is_fixed[i*fitter->param_num+j] )
      zNURBSFitterParam(fitter,i)[j] = zLimit( zNURBSFitterParam(fitter,i)[j] + dt[j],
        zBSplineParamKnotS(&fitter->param[j]), zBSplineParamKnotE(&fitter->param[j]) );
}

/* update the variables by a step of Levenberg-Marquardt's method. */
static bool _zNURBSFitUpdate(zNURBSFitter *fitter, int flag, int unit, double damp, zMat h, zVec x)
{
  int i, j;
  double *xp;

  zMatZero( h );
  zVecZero( x );
  for( i=0; i<fitter->point_num; i++ )
    _zNURBSFitAddPoint( fitter, i, flag, unit, damp, h, x );
  _zNURBSFitDamp( fitter->dim, unit, damp, h );
  for( i=0; i<fitter->cp_num; i++ )
    for( j=0; fitter->cp_is_fixed[i] && j<fitter->dim; j++ ){
      _zNURBSFitFix( h, i*unit+j );
      zVecSetElemNC( x, i*unit+j, 0 );
    }
  if( !zMatBandDecompCholesky( h, h ) ) return false;
  zLEBandSolveCholesky( h, x, x );
  if( flag & ZM_NURBS_FIT_WEIGHT )
    for( xp=zVecBufNC(x)+fitter->dim, i=0; i<fitter->cp_num; i++, xp+=unit )
      *xp = zLimit( *xp, -ZM_NURBS_FIT_WEIGHT_STEP_MAX, ZM_NURBS_FIT_WEIGHT_STEP_MAX );
  if( flag & ZM_NURBS_FIT_KNOT ) _zNURBSFitCorrectKnotStep( fitter, unit, x );
  if( flag & ZM_NURBS_FIT_PARAM ) /* the other variables before being updated are used. */
    for( i=0; i<fitter->point_num; i++ )
      _zNURBSFitUpdateParam( fitter, i, flag, unit, damp, x );
  for( xp=zVecBufNC(x), i=0; i<fitter->cp_num; i++, xp+=unit ){
    zRawVecAddDRC( zNURBSFitterCP(fitter,i), xp, fitter->dim );
    if( flag & ZM_NURBS_FIT_WEIGHT ) fitter->weight[i] *= exp( xp[fitter->dim] );
  }
  if( flag & ZM_NURBS_FIT_KNOT )
    for( i=fitter->param[0].order+1; i<fitter->cp_num; i++ )
      zBSplineParamKnot(&fitter->param[0],i) += zVecElemNC(x,_zNURBSFitKnotVar(i,unit));
  return true;
}

/* add a term to the coefficient matrix to make adjacent control points closer to each other. */
static void _zNURBSFitAddRidge(const zNURBSFitter *fitter, double ridge, zMat a)
{
  int i, j, n, d;

  n = zBSplineParamCPNum(&fitter->param[fitter->param_num-1]);
  for( i=0; i<fitter->cp_num; i++ )
    for( j=0; j<fitter->param_num; j++ ){
      d = j == 0 && fitter->param_num == 2 ? n : 1; /* distance to the next control point */
      if( d == 1 ? i % n == n - 1 : i + d >= fitter->cp_num ) continue;
      zMatElemNC(a,i,0) += ridge;
      zMatElemNC(a,i+d,0) += ridge;
      zMatElemNC(a,i,d) -= ridge;
    }
}

/* decompose the coefficient matrix of the linear least square method except the fixed control points. */
static bool _zNURBSFitLinearDecomp(const zNURBSFitter *fitter, const zMat a, zMat u)
{
  int i;

  zMatCopyNC( a, u );
  for( i=0; i<fitter->cp_num; i++ )
    if( fitter->cp_is_fixed[i] ) _zNURBSFitFix( u, i );
  return zMatBandDecompCholesky( u, u );
}

/* find the control points by the linear least square method. If the equation is singular due to a lack of
 * points, control points are weakly connected to the adjacent ones. */
static bool _zNURBSFitLinear(zNURBSFitter *fitter)
{
  int i, j, k;
  double dmax = 0, ridge, *b;
  zMat a, u;
  zVec x;
  bool result = false;

  a = zMatAlloc( fitter->cp_num, fitter->_band );
  u = zMatAlloc( fitter->cp_num, fitter->_band );
  x = zVecAlloc( fitter->cp_num );
  if( !a || !u || !x ) goto TERMINATE;
  zRawVecZero( ( b = fitter->_cp_prev ), fitter->cp_num * fitter->dim ); /* used for the right-hand side vectors */
  for( i=0; i<fitter->point_num; i++ ){
    _zNURBSFitEvalPoint( fitter, i, false );
    for( j=0; j<fitter->_basis_num; j++ ){
      zRawVecCatDRC( b+fitter->_index[j]*fitter->dim, fitter->_basis[j], zNURBSFitterPoint(fitter,i), fitter->dim );
      for( k=j; k<fitter->_basis_num; k++ )
        zMatElemNC(a,fitter->_index[j],fitter->_index[k]-fitter->_index[j]) += fitter->_basis[j] * fitter->_basis[k];
    }
  }
  for( i=0; i<fitter->cp_num; i++ ) dmax = zMax( dmax, zMatElemNC(a,i,0) );
  for( ridge=0; !( result = _zNURBSFitLinearDecomp( fitter, a, u ) ); ridge=ridge*ZM_NURBS_FIT_DAMP_RATIO ){
    if( ridge == 0 ) ridge = ZM_NURBS_FIT_RIDGE_INIT * dmax;
    if( !( ridge < dmax ) ) break; /* including not-a-number */
    _zNURBSFitAddRidge( fitter, ridge, a );
  }
  if( !result ) goto TERMINATE;
  for( i=0; i<fitter->cp_num; i++ ){ /* move the terms of the fixed control points to the right-hand side */
    if( !fitter->cp_is_fixed[i] ) continue;
    for( k=1; k<fitter->_band; k++ ){
      if( i + k < fitter->cp_num )
        zRawVecCatDRC( b+(i+k)*fitter->dim, -zMatElemNC(a,i,k), zNURBSFitterCP(fitter,i), fitter->dim );
      if( k <= i )
        zRawVecCatDRC( b+(i-k)*fitter->dim, -zMatElemNC(a,i-k,k), zNURBSFitterCP(fitter,i), fitter->dim );
    }
  }
  for( i=0; i<fitter->cp_num; i++ )
    if( fitter->cp_is_fixed[i] ) zRawVecCopy( zNURBSFitterCP(fitter,i), b+i*fitter->dim, fitter->dim );
  for( k=0; k<fitter->dim; k++ ){
    for( i=0; i<fitter->cp_num; i++ ) zVecSetElemNC( x, i, b[i*fitter->dim+k] );
    zLEBandSolveCholesky( u, x, x );
    for( i=0; i<fitter->cp_num; i++ ) fitter->cp[i*fitter->dim+k] = zVecElemNC(x,i);
  }
 TERMINATE:
  zMatFreeAtOnce( 2, a, u );
  zVecFree( x );
  return result;
}

/* save and restore the variables. */
static void _zNURBSFitSave(zNURBSFitter *fitter)
{
  zRawVecCopy( fitter->cp, fitter->_cp_prev, fitter->cp_num * fitter->dim );
  zRawVecCopy( fitter->weight, fitter->_weight_prev, fitter->cp_num );
  zRawVecCopy( fitter->t, fitter->_t_prev, fitter->point_num * fitter->param_num );
  if( fitter->_knot_prev )
    zRawVecCopy( zVecBufNC(fitter->param[0].knot), fitter->_knot_prev, zBSplineParamKnotNum(&fitter->param[0]) );
}
static void _zNURBSFitRestore(zNURBSFitter *fitter)
{
  zRawVecCopy( fitter->_cp_prev, fitter->cp, fitter->cp_num * fitter->dim );
  zRawVecCopy( fitter->_weight_prev, fitter->weight, fitter->cp_num );
  zRawVecCopy( fitter->_t_prev, fitter->t, fitter->point_num * fitter->param_num );
  if( fitter->_knot_prev )
    zRawVecCopy( fitter->_knot_prev, zVecBufNC(fitter->param[0].knot), zBSplineParamKnotNum(&fitter->param[0]) );
}

/* fit a NURBS curve or a NURBS surface to points by a NURBS fitter. */
int zNURBSFitterSolve(zNURBSFitter *fitter, int flag, double tol, int iter)
{
  int i, unit, band, count = -1;
  double damp = ZM_NURBS_FIT_DAMP_INIT, e, e_prev, e_min;
  zMat h = NULL;
  zVec x = NULL;

  if( !_zNURBSFitCheckParam( fitter ) ) return -1;
  if( ( flag & ZM_NURBS_FIT_KNOT ) && fitter->param_num == 2 ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_SURFACE_KNOT );
    return -1;
  }
  if( !fitter->_knot_prev || fitter->cp_num == fitter->param[0].order + 1 )
    flag &= ~ZM_NURBS_FIT_KNOT; /* no interior knots or no effect of them */
  _zNURBSFitInitParam( fitter, flag );
  if( !_zNURBSFitLinear( fitter ) ) return -1;
  if( !zIsFinite( ( e = _zNURBSFitEval( fitter ) ) ) ) return -1;
  if( !( flag & ZM_NURBS_FIT_ALL ) ) return 0; /* iteration is not required */

  unit = fitter->dim + ( flag & ZM_NURBS_FIT_WEIGHT ? 1 : 0 ) + ( flag & ZM_NURBS_FIT_KNOT ? 1 : 0 );
  band = flag & ZM_NURBS_FIT_KNOT ? _zNURBSFitKnotNum(fitter) : fitter->_band;
  h = zMatAlloc( fitter->cp_num * unit, ( band < fitter->cp_num ? band : fitter->cp_num ) * unit );
  x = zVecAlloc( fitter->cp_num * unit );
  if( !h || !x ) goto TERMINATE;
  for( e_min=0, i=0; i<fitter->point_num*fitter->dim; i++ ) /* the order of round-off errors */
    e_min = zMax( e_min, fabs( fitter->point[i] ) );
  e_min = fitter->point_num * zSqr( zTOL * e_min );
  if( tol == 0 ) tol = ZM_NURBS_FIT_TOL_DEFAULT;
  ZM_ITER_INIT( iter );
  for( count=0; count<iter && e>e_min; count++ ){
    _zNURBSFitSave( fitter );
    e_prev = e;
    while( !_zNURBSFitUpdate( fitter, flag, unit, damp, h, x ) || !( ( e = _zNURBSFitEval( fitter ) ) < e_prev ) ){
      _zNURBSFitRestore( fitter );
      if( ( damp *= ZM_NURBS_FIT_DAMP_RATIO ) > ZM_NURBS_FIT_DAMP_MAX ) goto TERMINATE; /* no more decrease */
    }
    damp = zMax( damp / ZM_NURBS_FIT_DAMP_RATIO, ZM_NURBS_FIT_DAMP_MIN );
    if( e_prev - e <= tol * e_prev ){
      count++;
      break;
    }
  }
 TERMINATE:
  zMatFree( h );
  zVecFree( x );
  return count;
}

/* parameters on a NURBS curve proportional to the chord length of a sequence of points. */
zVec zNURBSChordLengthParam(const zNURBS *nurbs, const zVecArray *point, zVec t)
{
  int i, n;
  double s = 0, ts, te;

  if( ( n = zArraySize(point) ) == 0 ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_NOPOINT );
    return NULL;
  }
  if( zVecSizeNC(t) != n ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return NULL;
  }
  zVecSetElemNC( t, 0, 0 );
  for( i=1; i<n; i++ )
    zVecSetElemNC( t, i, ( s += zVecDist( *zArrayElemNC(point,i-1), *zArrayElemNC(point,i) ) ) );
  if( s == 0 )
    for( s=n-1, i=1; i<n; i++ ) zVecSetElemNC( t, i, i );
  ts = zNURBSKnotS(nurbs);
  te = zNURBSKnotE(nurbs);
  for( i=0; i<n-1; i++ )
    zVecSetElemNC( t, i, zLimit( ts + ( te - ts ) * ( n == 1 ? 0 : zVecElemNC(t,i) / s ), ts, te ) );
  zVecSetElemNC( t, n-1, n == 1 ? ts : te );
  return t;
}

/* fit a NURBS curve to a sequence of points. */
int zNURBSFit(zNURBS *nurbs, const zVecArray *point, zVec t, int flag, double tol, int iter)
{
  zNURBSFitter fitter;
  zVec param;
  int i, n, dim, ret = -1;

  if( ( n = zArraySize(point) ) == 0 ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_NOPOINT );
    return -1;
  }
  dim = zVecSize( zNURBSCP(nurbs,0) );
  for( i=0; i<n; i++ )
    if( zVecSize( *zArrayElemNC(point,i) ) != dim ){
      ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
      return -1;
    }
  if( t && zVecSizeNC(t) != n ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  if( ( flag & ZM_NURBS_FIT_FIX_END ) &&
      ( zNURBSKnot(nurbs,0) != zNURBSKnotS(nurbs) || zNURBSKnot(nurbs,zNURBSKnotNum(nurbs)-1) != zNURBSKnotE(nurbs) ) ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_UNCLAMPED );
    return -1;
  }
  if( !( param = t ? zVecClone( t ) : zVecAlloc( n ) ) ) return -1;
  if( !zNURBSFitterAlloc( &fitter, &nurbs->param, NULL, dim, n ) ) goto TERMINATE;
  if( !t ) zNURBSChordLengthParam( nurbs, point, param );
  zRawVecCopy( zVecBufNC(param), fitter.t, n );
  for( i=0; i<n; i++ )
    zRawVecCopy( zVecBufNC(*zArrayElemNC(point,i)), fitter.point+i*dim, dim );
  for( i=0; i<zNURBSCPNum(nurbs); i++ ){
    zRawVecCopy( zVecBufNC(zNURBSCP(nurbs,i)), fitter.cp+i*dim, dim );
    fitter.weight[i] = zNURBSWeight(nurbs,i);
  }
  if( flag & ZM_NURBS_FIT_FIX_END ){
    zRawVecCopy( fitter.point, fitter.cp, dim );
    zRawVecCopy( fitter.point+(n-1)*dim, fitter.cp+(zNURBSCPNum(nurbs)-1)*dim, dim );
    fitter.cp_is_fixed[0] = fitter.cp_is_fixed[zNURBSCPNum(nurbs)-1] = true;
  }
  if( ( ret = zNURBSFitterSolve( &fitter, flag, tol, iter ) ) >= 0 ){
    for( i=0; i<zNURBSCPNum(nurbs); i++ ){
      zRawVecCopy( fitter.cp+i*dim, zVecBufNC(zNURBSCP(nurbs,i)), dim );
      zNURBSSetWeight( nurbs, i, fitter.weight[i] );
    }
    if( flag & ZM_NURBS_FIT_KNOT ) zVecCopyNC( fitter.param[0].knot, nurbs->param.knot );
    if( t && ( flag & ZM_NURBS_FIT_PARAM ) ) zRawVecCopy( fitter.t, zVecBufNC(t), n );
  }
  zNURBSFitterFree( &fitter );
 TERMINATE:
  zVecFree( param );
  return ret;
}
