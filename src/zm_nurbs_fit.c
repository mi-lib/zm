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
 * knots of a curve are also inserted between the control points, which widens the band. Those of a surface
 * and those of a curve with control points to coincide with others are eliminated separately.
 * The control points to coincide with others share the variables with them. The independent ones are numbered
 * so that the band is as narrow as possible, where closed curves and surfaces are folded, if necessary.
 * The control points are regularized by the squared sum of the second-order differences of them, which was
 * proposed by
 * P. H. C. Eilers and B. D. Marx, Flexible smoothing with B-splines and penalties, Statistical Science,
 * Vol. 11, No. 2, pp. 89-121, 1996.
 * It is modified here so as to accept nonuniform knots and to be canceled at multiplexed knots. */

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
  fitter->cp_is_fixed = fitter->weight_is_fixed = fitter->_t_is_fixed = NULL;
  fitter->cp_same = NULL;
  fitter->reg_coeff = 0;
  fitter->_diff_num = 0;
  fitter->_diff_cp = NULL;
  fitter->_diff_coef = NULL;
  fitter->_basis_num = fitter->_band = 0;
  fitter->_cp_prev = fitter->_weight_prev = fitter->_t_prev = NULL;
  fitter->_var_num = fitter->_cp_basis_num = 0;
  fitter->_var = fitter->_var_cp = fitter->_cp_index = fitter->_cp_slot = fitter->_index = NULL;
  fitter->_cp_basis = NULL;
  fitter->_basis = fitter->_err = fitter->_tan = fitter->_proj = fitter->_arm = fitter->_proj_arm = NULL;
  fitter->_knot_num = 0;
  fitter->_knot_index = NULL;
  fitter->_knot_prev[0] = fitter->_knot_prev[1] = NULL;
  fitter->_knot_diff = fitter->_knot_tan = NULL;
  fitter->_den = 0;
  fitter->_b[0] = fitter->_b[1] = fitter->_db[0] = fitter->_db[1] = NULL;
  return fitter;
}

/* allocate a NURBS fitter. */
zNURBSFitter *zNURBSFitterAlloc(zNURBSFitter *fitter, const zBSplineParam *param1, const zBSplineParam *param2, int dim, int point_num)
{
  int i, order, param_num;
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
  for( fitter->cp_num=1, fitter->_cp_basis_num=1, i=0; i<param_num; i++ ){
    fitter->cp_num *= zBSplineParamCPNum(&fitter->param[i]);
    fitter->_cp_basis_num *= fitter->param[i].order + 1;
  }
  fitter->_basis_num = fitter->_cp_basis_num;
  result = ( fitter->cp = zAlloc( double, fitter->cp_num * dim ) ) &&
           ( fitter->cp_is_fixed = zAlloc( bool, fitter->cp_num ) ) &&
           ( fitter->cp_same = zAlloc( int, fitter->cp_num ) ) &&
           ( fitter->weight = zAlloc( double, fitter->cp_num ) ) &&
           ( fitter->weight_is_fixed = zAlloc( bool, fitter->cp_num ) ) &&
           ( fitter->point = zAlloc( double, point_num * dim ) ) &&
           ( fitter->t = zAlloc( double, point_num * param_num ) ) &&
           ( fitter->_t_is_fixed = zAlloc( bool, point_num * param_num ) ) &&
           ( fitter->_cp_prev = zAlloc( double, fitter->cp_num * dim ) ) &&
           ( fitter->_weight_prev = zAlloc( double, fitter->cp_num ) ) &&
           ( fitter->_t_prev = zAlloc( double, point_num * param_num ) ) &&
           ( fitter->_var = zAlloc( int, fitter->cp_num ) ) &&
           ( fitter->_var_cp = zAlloc( int, fitter->cp_num ) ) &&
           ( fitter->_diff_cp = zAlloc( int, 3 * param_num * fitter->cp_num ) ) &&
           ( fitter->_diff_coef = zAlloc( double, 3 * param_num * fitter->cp_num ) ) &&
           ( fitter->_cp_index = zAlloc( int, fitter->_basis_num ) ) &&
           ( fitter->_cp_basis = zAlloc( double, fitter->_basis_num ) ) &&
           ( fitter->_cp_slot = zAlloc( int, fitter->_basis_num ) ) &&
           ( fitter->_index = zAlloc( int, fitter->_basis_num ) ) &&
           ( fitter->_basis = zAlloc( double, fitter->_basis_num ) ) &&
           ( fitter->_err = zAlloc( double, dim ) ) &&
           ( fitter->_tan = zAlloc( double, param_num * dim ) ) &&
           ( fitter->_proj = zAlloc( double, dim * dim ) ) &&
           ( fitter->_arm = zAlloc( double, fitter->_basis_num * dim ) ) &&
           ( fitter->_proj_arm = zAlloc( double, fitter->_basis_num * dim ) );
  for( i=0; result && i<param_num; i++ )
    result = ( fitter->_b[i] = zAlloc( double, fitter->param[i].order + 1 ) ) &&
             ( fitter->_db[i] = zAlloc( double, fitter->param[i].order + 1 ) ) &&
             ( fitter->_knot_prev[i] = zAlloc( double, zBSplineParamKnotNum(&fitter->param[i]) ) );
  order = fitter->param[0].order > fitter->param[1].order ? fitter->param[0].order : fitter->param[1].order;
  if( result && order > 0 ){
    fitter->_knot_num = 2 * ( fitter->param[0].order + fitter->param[1].order );
    result = ( fitter->_knot_index = zAlloc( int, fitter->_knot_num ) ) &&
             ( fitter->_knot_diff = zAlloc( double, 2 * order * ( order + 1 ) ) ) &&
             ( fitter->_knot_tan = zAlloc( double, fitter->_knot_num * dim ) );
  }
  if( !result ){
    ZALLOCERROR();
    zNURBSFitterFree( fitter );
    return NULL;
  }
  for( i=0; i<fitter->cp_num; i++ ){
    fitter->weight[i] = 1;
    fitter->cp_same[i] = fitter->_var[i] = fitter->_var_cp[i] = i;
  }
  fitter->_var_num = fitter->cp_num;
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
  zFree( fitter->cp_same );
  zFree( fitter->weight_is_fixed );
  zFree( fitter->_var );
  zFree( fitter->_var_cp );
  zFree( fitter->_diff_cp );
  zFree( fitter->_diff_coef );
  zFree( fitter->_cp_index );
  zFree( fitter->_cp_basis );
  zFree( fitter->_cp_slot );
  zFree( fitter->_index );
  zFree( fitter->_basis );
  zFree( fitter->_err );
  zFree( fitter->_tan );
  zFree( fitter->_proj );
  zFree( fitter->_arm );
  zFree( fitter->_proj_arm );
  zFree( fitter->_knot_index );
  zFree( fitter->_knot_diff );
  zFree( fitter->_knot_tan );
  for( i=0; i<2; i++ ){
    zFree( fitter->_b[i] );
    zFree( fitter->_db[i] );
    zFree( fitter->_knot_prev[i] );
    zBSplineParamFree( &fitter->param[i] );
  }
  zNURBSFitterInit( fitter );
}

#define _zNURBSFitTan(fitter,i)   ( (fitter)->_tan + (i) * (fitter)->dim )

/* put the basis functions of the control points which share variables together, and arrange them in the order
 * of the variables. */
static void _zNURBSFitMergeBasis(zNURBSFitter *fitter)
{
  int i, j, k, v;

  for( fitter->_basis_num=0, i=0; i<fitter->_cp_basis_num; i++ ){
    v = fitter->_var[fitter->_cp_index[i]];
    for( j=fitter->_basis_num; j>0 && fitter->_index[j-1]>v; j-- );
    if( j == 0 || fitter->_index[j-1] != v ){
      for( k=fitter->_basis_num++; k>j; k-- ){
        fitter->_index[k] = fitter->_index[k-1];
        fitter->_basis[k] = fitter->_basis[k-1];
      }
      fitter->_index[j] = v;
      fitter->_basis[j++] = 0;
    }
    fitter->_basis[j-1] += fitter->_cp_basis[i] / fitter->_den;
  }
}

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
      fitter->_cp_index[m] = ( seg[0] - n1 + 1 + j ) * o2 + ( fitter->param_num == 1 ? 0 : seg[1] - n2 + 1 + k );
      b = fitter->weight[fitter->_cp_index[m]];
      fitter->_cp_basis[m] = b * fitter->_b[0][j] * ( fitter->param_num == 1 ? 1 : fitter->_b[1][k] );
      den += fitter->_cp_basis[m];
      zRawVecCatDRC( fitter->_err, fitter->_cp_basis[m], zNURBSFitterCP(fitter,fitter->_cp_index[m]), fitter->dim );
      if( !with_tan ) continue;
      for( l=0; l<fitter->param_num; l++ ){
        if( fitter->_t_is_fixed[i*fitter->param_num+l] ) continue;
        b = fitter->weight[fitter->_cp_index[m]] * ( l == 0 ? fitter->_db[0][j] : fitter->_b[0][j] );
        if( fitter->param_num == 2 ) b *= l == 0 ? fitter->_b[1][k] : fitter->_db[1][k];
        dden[l] += b;
        zRawVecCatDRC( _zNURBSFitTan(fitter,l), b, zNURBSFitterCP(fitter,fitter->_cp_index[m]), fitter->dim );
      }
    }
  fitter->_den = den;
  _zNURBSFitMergeBasis( fitter );
  for( j=0; j<fitter->dim; j++ ){
    fitter->_err[j] /= den;
    for( l=0; l<fitter->param_num; l++ ){
      tan = _zNURBSFitTan(fitter,l);
      tan[j] = ( tan[j] - dden[l] * fitter->_err[j] ) / den;
    }
    fitter->_err[j] -= zNURBSFitterPoint(fitter,i)[j];
  }
}

/* coefficients of the second-order difference about the i-th control point along an axis, namely, twice the
 * deviation of it from the line that connects the adjacent ones, where the control points are supposed to be
 * at the averages of the knots. They are (1,-2,1) for uniform knots. The difference is weighted according to
 * the span of the interior knots of the basis function, so that it vanishes if they are multiplexed up to the
 * order to form a corner. */
static void _zNURBSFitDiffCoef(const zBSplineParam *param, int i, double coef[3])
{
  int p, n;
  double *u, h1, h2, w = 1;

  coef[0] = coef[2] = 1;
  coef[1] = -2;
  if( ( p = param->order ) == 0 ) return;
  n = zBSplineParamCPNum(param);
  u = zVecBufNC(param->knot);
  h1 = u[i+p] - u[i]; /* proportional to the distances between the averages of the knots */
  h2 = u[i+p+1] - u[i+1];
  if( p > 1 )
    w = zMin( ( u[i+p] - u[i+1] ) * ( n - p ) / ( ( u[n] - u[p] ) * ( p - 1 ) ), 1 );
  if( !( w > 0 && h1 + h2 > 0 ) ){
    coef[0] = coef[1] = coef[2] = 0;
    return;
  }
  w = sqrt( w );
  coef[0] = 2 * w * h2 / ( h1 + h2 );
  coef[1] = -2 * w;
  coef[2] = 2 * w * h1 / ( h1 + h2 );
}

/* set the second-order differences of the control points for the current knots. Those only of control points
 * to coincide with others are excluded in order not to be counted twice. */
static void _zNURBSFitSetDiff(zNURBSFitter *fitter)
{
  int axis, i, j, k, n, step, *cp;
  double coef[3];

  fitter->_diff_num = 0;
  if( fitter->reg_coeff == 0 ) return;
  for( axis=0; axis<fitter->param_num; axis++ ){
    n = zBSplineParamCPNum(&fitter->param[axis]);
    step = axis == 0 ? fitter->cp_num / n : 1;
    for( i=1; i<n-1; i++ ){
      _zNURBSFitDiffCoef( &fitter->param[axis], i, coef );
      for( j=0; j<fitter->cp_num/n; j++ ){
        cp = fitter->_diff_cp + 3 * fitter->_diff_num;
        for( k=0; k<3; k++ ) cp[k] = ( i - 1 + k ) * step + j * ( axis == 0 ? 1 : n );
        if( fitter->cp_same[cp[0]] != cp[0] && fitter->cp_same[cp[1]] != cp[1] && fitter->cp_same[cp[2]] != cp[2] ) continue;
        zRawVecCopy( coef, fitter->_diff_coef+3*fitter->_diff_num, 3 );
        fitter->_diff_num++;
      }
    }
  }
}

/* weight on the squared sum of the second-order differences. */
#define _zNURBSFitDiffWeight(fitter) ( (fitter)->reg_coeff * (fitter)->point_num / (fitter)->_var_num )

/* the k-th component of the i-th second-order difference. */
static double _zNURBSFitDiff(const zNURBSFitter *fitter, int i, int k)
{
  int j;
  double diff = 0;

  for( j=0; j<3; j++ )
    diff += fitter->_diff_coef[3*i+j] * zNURBSFitterCP(fitter,fitter->_diff_cp[3*i+j])[k];
  return diff;
}

/* add the regularization term to a coefficient matrix for the first dim ones of unit variables for each
 * control point, and to the right-hand side vector unless it is the null pointer. */
static void _zNURBSFitAddDiff(const zNURBSFitter *fitter, int unit, int dim, zMat h, zVec g)
{
  int i, j1, j2, k, v1, v2;
  double w, diff, *coef;

  w = _zNURBSFitDiffWeight(fitter);
  for( i=0; i<fitter->_diff_num; i++ ){
    coef = fitter->_diff_coef + 3 * i;
    for( j1=0; j1<3; j1++ ){
      v1 = fitter->_var[fitter->_diff_cp[3*i+j1]];
      for( j2=0; j2<3; j2++ )
        if( ( v2 = fitter->_var[fitter->_diff_cp[3*i+j2]] ) >= v1 )
          for( k=0; k<dim; k++ )
            zMatElemNC(h,v1*unit+k,(v2-v1)*unit) += w * coef[j1] * coef[j2];
    }
    for( k=0; g && k<dim; k++ ){
      diff = w * _zNURBSFitDiff( fitter, i, k );
      for( j1=0; j1<3; j1++ )
        zVecElemNC(g,fitter->_var[fitter->_diff_cp[3*i+j1]]*unit+k) -= coef[j1] * diff;
    }
  }
}

/* bandwidth of the normal equation in terms of the control points, where var is a list of the variables
 * corresponding to the control points. */
static int _zNURBSFitBand(const zNURBSFitter *fitter, const int *var)
{
  int order[2] = { 0, 0 }, num[2] = { 1, 1 };
  int s0, s1, i, j, v, vmin, vmax, band = 0;

  for( i=0; i<fitter->param_num; i++ ){
    num[i] = zBSplineParamCPNum(&fitter->param[i]);
    order[i] = fitter->param[i].order;
    if( order[i] == 0 && num[i] > 1 ) order[i] = 1; /* to connect adjacent control points */
  }
  for( s0=0; s0+order[0]<num[0]; s0++ )
    for( s1=0; s1+order[1]<num[1]; s1++ ){
      for( vmin=fitter->cp_num, vmax=0, i=s0; i<=s0+order[0]; i++ )
        for( j=s1; j<=s1+order[1]; j++ ){
          v = var[i*num[1]+j];
          if( v < vmin ) vmin = v;
          if( v > vmax ) vmax = v;
        }
      if( vmax - vmin >= band ) band = vmax - vmin + 1;
    }
  for( i=0; i<fitter->_diff_num; i++ ) /* may exceed the above band for orders less than 2 */
    for( j=0; j<3; j++ ){
      v = abs( var[fitter->_diff_cp[3*i+j]] - var[fitter->_diff_cp[3*i+(j+1)%3]] );
      if( v >= band ) band = v + 1;
    }
  return band;
}

/* number the independent control points, where those along an axis (outer) are chosen in the outer loop, and
 * are folded so as to choose them from the both ends alternately if fold is the true value. root is a list of
 * the independent control points corresponding to all the control points. It returns the number of the
 * independent control points. */
static int _zNURBSFitNumber(const zNURBSFitter *fitter, const int *root, int outer, bool fold, int *var)
{
  int i, j, k, n1, n2, step, count = 0;

  n1 = zBSplineParamCPNum(&fitter->param[outer]);
  n2 = fitter->cp_num / n1;
  step = outer == 0 ? n2 : 1;
  for( i=0; i<fitter->cp_num; i++ ) var[i] = -1;
  for( i=0; i<n1; i++ )
    for( j=0; j<n2; j++ ){
      k = !fold ? i : ( i % 2 == 0 ? i / 2 : n1 - 1 - i / 2 );
      k = root[k * step + j * ( outer == 0 ? 1 : n1 )];
      if( var[k] < 0 ) var[k] = count++;
    }
  for( i=0; i<fitter->cp_num; i++ ) var[i] = var[root[i]];
  return count;
}

/* assign variables to the control points so that the band is the narrowest, and make the control points and
 * the weights to coincide with others equal to them. */
static bool _zNURBSFitArrange(zNURBSFitter *fitter)
{
  int i, k, band, *root, *var;
  bool result = false;

  root = zAlloc( int, fitter->cp_num );
  var = zAlloc( int, fitter->cp_num );
  if( !root || !var ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  for( i=0; i<fitter->cp_num; i++ ){
    if( ( k = fitter->cp_same[i] ) < 0 || k > i ){
      ZRUNERROR( ZM_ERR_NURBS_FIT_INVALID_SAME, i, k );
      goto TERMINATE;
    }
    root[i] = k == i ? i : root[k];
  }
  _zNURBSFitSetDiff( fitter );
  for( fitter->_band=0, i=0; i<2*fitter->param_num; i++ ){
    fitter->_var_num = _zNURBSFitNumber( fitter, root, i / 2, i % 2 == 1, var );
    band = _zNURBSFitBand( fitter, var );
    if( fitter->_band > 0 && band >= fitter->_band ) continue;
    fitter->_band = band;
    memcpy( fitter->_var, var, sizeof(int)*fitter->cp_num );
  }
  for( i=0; i<fitter->cp_num; i++ ){
    fitter->_var_cp[fitter->_var[i]] = root[i];
    if( root[i] == i ) continue;
    zRawVecCopy( zNURBSFitterCP(fitter,root[i]), zNURBSFitterCP(fitter,i), fitter->dim );
    fitter->weight[i] = fitter->weight[root[i]];
  }
  result = true;
 TERMINATE:
  zFree( root );
  zFree( var );
  return result;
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

/* function to be minimized, which is the sum of the squared distances and the regularization term for the
 * current knots. */
static double _zNURBSFitCost(zNURBSFitter *fitter)
{
  int i, k;
  double sum = 0;

  _zNURBSFitSetDiff( fitter );
  for( i=0; i<fitter->_diff_num; i++ )
    for( k=0; k<fitter->dim; k++ ) sum += zSqr( _zNURBSFitDiff( fitter, i, k ) );
  return _zNURBSFitEval( fitter ) + _zNURBSFitDiffWeight(fitter) * sum;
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
      fitter->_arm[j*fitter->dim+k] = zNURBSFitterCP(fitter,fitter->_var_cp[fitter->_index[j]])[k] - ( zNURBSFitterPoint(fitter,i)[k] + fitter->_err[k] );
}

/* normal equation. The variables with respect to the control points and the weights have a symmetric band
 * matrix. The knots of a curve are inserted between them, while those of a surface are arranged after them,
 * since they affect too many control points to be included in the band. Those of a curve are also arranged
 * after them if any control points share variables. */
typedef struct{
  bool with_knot; /* true if the knots are included in the band matrix */
  int unit;     /* number of variables for a control point */
  int size;     /* number of variables in the band matrix */
  int knot_num; /* number of the knots out of the band matrix */
  zMat h;       /* symmetric band matrix */
  zMat b;       /* components about the knots (row) and the variables in the band matrix (column) */
  zMat hb;      /* b multiplied by the inverse of h */
  zMat d;       /* components about the knots in the same format with h */
  zVec x;       /* right-hand side vector and the answer */
} _zNURBSFitEq;

/* free a normal equation. */
static void _zNURBSFitEqFree(_zNURBSFitEq *eq)
{
  zMatFreeAtOnce( 4, eq->h, eq->b, eq->hb, eq->d );
  zVecFree( eq->x );
}

/* number of the knots to be optimized along an axis */
static int _zNURBSFitKnotNum(const zNURBSFitter *fitter, int axis)
{
  const zBSplineParam *param;

  if( axis >= fitter->param_num ) return 0;
  param = &fitter->param[axis];
  return param->order == 0 ? 0 : zBSplineParamCPNum(param) - param->order - 1;
}

/* allocate a normal equation. */
static bool _zNURBSFitEqAlloc(_zNURBSFitEq *eq, const zNURBSFitter *fitter, int flag)
{
  int band;

  band = fitter->_band;
  eq->unit = fitter->dim + ( flag & ZM_NURBS_FIT_WEIGHT ? 1 : 0 );
  eq->knot_num = 0;
  eq->with_knot = false;
  eq->b = eq->hb = eq->d = NULL;
  if( flag & ZM_NURBS_FIT_KNOT ){
    if( fitter->param_num == 1 && fitter->_var_num == fitter->cp_num ){
      eq->with_knot = true;
      eq->unit++;
      band = 2 * fitter->param[0].order;
      if( band < fitter->_band ) band = fitter->_band;
      if( band > fitter->cp_num ) band = fitter->cp_num;
    } else
      eq->knot_num = _zNURBSFitKnotNum(fitter,0) + _zNURBSFitKnotNum(fitter,1);
  }
  eq->size = fitter->_var_num * eq->unit;
  eq->h = zMatAlloc( eq->size, band * eq->unit );
  eq->x = zVecAlloc( eq->size + eq->knot_num );
  if( eq->knot_num > 0 ){
    eq->b = zMatAlloc( eq->knot_num, eq->size );
    eq->hb = zMatAlloc( eq->knot_num, eq->size );
    eq->d = zMatAllocSqr( eq->knot_num );
    if( !eq->b || !eq->hb || !eq->d ) return false;
  }
  return eq->h && eq->x;
}

/* add a value to the (i,j) and (j,i) components of the coefficient matrix. */
static void _zNURBSFitEqAdd(_zNURBSFitEq *eq, int i, int j, double val)
{
  int k;

  if( i > j ){
    k = i; i = j; j = k;
  }
  if( j < eq->size )
    zMatElemNC(eq->h,i,j-i) += val;
  else if( i < eq->size )
    zMatElemNC(eq->b,j-eq->size,i) += val;
  else
    zMatElemNC(eq->d,i-eq->size,j-i) += val;
}

/* solve a normal equation, where the knots out of the band matrix are found from the reduced equation
 *  ( d - b h^-1 b^T ) y = g - b h^-1 f
 * for the right-hand side vectors f and g about the variables in the band matrix and the knots. */
static bool _zNURBSFitEqSolve(_zNURBSFitEq *eq)
{
  int i, j;
  zVecStruct f, g, bi, hbi;

  zVecAssignArray( &f, eq->size, zVecBufNC(eq->x) );
  if( !zMatBandDecompCholesky( eq->h, eq->h ) ) return false;
  zLEBandSolveCholesky( eq->h, &f, &f );
  if( eq->knot_num == 0 ) return true;
  zVecAssignArray( &g, eq->knot_num, zVecBufNC(eq->x)+eq->size );
  for( i=0; i<eq->knot_num; i++ ){
    zVecAssignArray( &bi, eq->size, zMatRowBufNC(eq->b,i) );
    zVecAssignArray( &hbi, eq->size, zMatRowBufNC(eq->hb,i) );
    zLEBandSolveCholesky( eq->h, &bi, &hbi );
    zVecElemNC(&g,i) -= zRawVecInnerProd( zVecBufNC(&bi), zVecBufNC(&f), eq->size );
    for( j=0; j<=i; j++ )
      zMatElemNC(eq->d,j,i-j) -= zRawVecInnerProd( zMatRowBufNC(eq->b,j), zVecBufNC(&hbi), eq->size );
  }
  if( !zMatBandDecompCholesky( eq->d, eq->d ) ) return false;
  zLEBandSolveCholesky( eq->d, &g, &g );
  for( i=0; i<eq->knot_num; i++ )
    zRawVecCatDRC( zVecBufNC(&f), -zVecElemNC(&g,i), zMatRowBufNC(eq->hb,i), eq->size );
  return true;
}

/* index of the variable that corresponds to the k-th knot along an axis. That of a curve is coupled with the
 * (k-1)-th control point. */
static int _zNURBSFitKnotVar(const zNURBSFitter *fitter, const _zNURBSFitEq *eq, int axis, int k)
{
  if( eq->with_knot ) return k * eq->unit - 1;
  k += eq->size - fitter->param[axis].order - 1;
  return axis == 0 ? k : k + _zNURBSFitKnotNum(fitter,0);
}

/* derivatives of the i-th point on the curve or the surface with respect to the knots which affect it, and the
 * indices of the variables corresponding to them, which are negative for the knots to be fixed. It has to be
 * called after _zNURBSFitArm(). */
static void _zNURBSFitKnotTan(zNURBSFitter *fitter, const _zNURBSFitEq *eq, int i)
{
  int axis, seg, order, j, k, l, m;
  double *diff, *kt, b;

  for( j=0; j<fitter->_cp_basis_num; j++ ) /* correspondence of the control points to the merged ones */
    for( fitter->_cp_slot[j]=0; fitter->_index[fitter->_cp_slot[j]]!=fitter->_var[fitter->_cp_index[j]]; fitter->_cp_slot[j]++ );
  zRawVecZero( fitter->_knot_tan, fitter->_knot_num * fitter->dim );
  for( m=0, axis=0; axis<fitter->param_num; axis++ ){
    order = fitter->param[axis].order;
    if( order == 0 ) continue;
    seg = zBSplineParamBasisKnotDiff( &fitter->param[axis], zNURBSFitterParam(fitter,i)[axis], fitter->_knot_diff );
    for( k=0; k<2*order; k++, m++ ){
      l = seg - order + 1 + k;
      if( l <= order || l >= zBSplineParamCPNum(&fitter->param[axis]) ){
        fitter->_knot_index[m] = -1;
        continue;
      }
      fitter->_knot_index[m] = _zNURBSFitKnotVar( fitter, eq, axis, l );
      diff = fitter->_knot_diff + k * ( order + 1 );
      kt = fitter->_knot_tan + m * fitter->dim;
      for( j=0; j<fitter->_cp_basis_num; j++ ){
        if( fitter->param_num == 1 )
          b = diff[j];
        else{
          l = fitter->param[1].order + 1;
          b = axis == 0 ? diff[j/l] * fitter->_b[1][j%l] : fitter->_b[0][j/l] * diff[j%l];
        }
        zRawVecCatDRC( kt, b * fitter->weight[fitter->_cp_index[j]] / fitter->_den,
          fitter->_arm+fitter->_cp_slot[j]*fitter->dim, fitter->dim );
      }
    }
  }
}

/* add the components with respect to the knots at a point to the normal equation. */
static void _zNURBSFitAddPointKnot(zNURBSFitter *fitter, int flag, _zNURBSFitEq *eq)
{
  int j, k, l, var, var2;
  double *kt, *pk;

  pk = fitter->_proj_arm; /* reused */
  for( k=0; k<fitter->_knot_num; k++ ){
    if( ( var = fitter->_knot_index[k] ) < 0 ) continue;
    kt = fitter->_knot_tan + k * fitter->dim;
    zRawVecZero( pk, fitter->dim );
    for( l=0; l<fitter->dim; l++ )
      zRawVecCatDRC( pk, kt[l], fitter->_proj+l*fitter->dim, fitter->dim );
    zVecElemNC(eq->x,var) -= zRawVecInnerProd( pk, fitter->_err, fitter->dim );
    for( j=0; j<fitter->_basis_num; j++ ){
      var2 = fitter->_index[j] * eq->unit;
      for( l=0; l<fitter->dim; l++ )
        _zNURBSFitEqAdd( eq, var, var2+l, fitter->_basis[j] * pk[l] );
      if( flag & ZM_NURBS_FIT_WEIGHT )
        _zNURBSFitEqAdd( eq, var, var2+fitter->dim,
          fitter->_basis[j] * zRawVecInnerProd( pk, fitter->_arm+j*fitter->dim, fitter->dim ) );
    }
    for( j=k; j<fitter->_knot_num; j++ )
      if( fitter->_knot_index[j] >= 0 )
        _zNURBSFitEqAdd( eq, var, fitter->_knot_index[j],
          zRawVecInnerProd( pk, fitter->_knot_tan+j*fitter->dim, fitter->dim ) );
  }
}

/* add the i-th point to the normal equation. */
static void _zNURBSFitAddPoint(zNURBSFitter *fitter, int i, int flag, double damp, _zNURBSFitEq *eq)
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
    gp = zVecBufNC(eq->x) + fitter->_index[j1] * eq->unit;
    for( k=0; k<dim; k++ ){
      for( l=0; l<dim; l++ ) gp[l] -= fitter->_basis[j1] * fitter->_proj[k*dim+l] * fitter->_err[k];
      if( flag & ZM_NURBS_FIT_WEIGHT ) gp[dim] -= fitter->_basis[j1] * pa[k] * fitter->_err[k];
    }
    for( j2=j1; j2<fitter->_basis_num; j2++ ){
      b = fitter->_basis[j1] * fitter->_basis[j2];
      for( k=0; k<n; k++ ){
        /* hp[l] corresponds to the k-th variable of the former and the l-th variable of the latter */
        hp = zMatRowBufNC(eq->h,fitter->_index[j1]*eq->unit+k) + ( fitter->_index[j2] - fitter->_index[j1] ) * eq->unit - k;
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
    _zNURBSFitKnotTan( fitter, eq, i );
    _zNURBSFitAddPointKnot( fitter, flag, eq );
  }
}

/* damp the diagonal components of a symmetric band matrix from the first row at intervals of step in proportion
 * to themselves, where they are bounded below relatively to the maximum value. */
static void _zNURBSFitDampDiag(zMat h, int first, int num, int step, double damp)
{
  int i;
  double dmax = 0, *d;

  for( i=0; i<num; i++ )
    dmax = zMax( dmax, zMatElemNC(h,first+i*step,0) );
  for( i=0; i<num; i++ ){
    d = zMatRowBufNC(h,first+i*step);
    d[0] = dmax == 0 ? 1 : d[0] + damp * zMax( d[0], ZM_NURBS_FIT_DIAG_MIN * dmax );
  }
}

/* damp the normal equation for each component of the control points, the weights and the knots. */
static void _zNURBSFitDamp(const zNURBSFitter *fitter, double damp, _zNURBSFitEq *eq)
{
  int i;

  for( i=0; i<eq->unit; i++ )
    _zNURBSFitDampDiag( eq->h, i, fitter->_var_num, eq->unit, damp );
  if( eq->knot_num == 0 ) return;
  _zNURBSFitDampDiag( eq->d, 0, _zNURBSFitKnotNum(fitter,0), 1, damp );
  _zNURBSFitDampDiag( eq->d, _zNURBSFitKnotNum(fitter,0), _zNURBSFitKnotNum(fitter,1), 1, damp );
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

/* correct a step of the knots along an axis, so that the knots do not get out of order and are not duplicated more than the
 * order. The knots that pass each other are put together at the average position. */
static void _zNURBSFitCorrectKnotStep(zNURBSFitter *fitter, int axis, _zNURBSFitEq *eq)
{
  int i, j, p, n, step;
  double *u, *x, s, span, ts, te;
#define _x(i) x[((i)-p-1)*step]

  if( _zNURBSFitKnotNum(fitter,axis) == 0 ) return;
  p = fitter->param[axis].order;
  n = zBSplineParamCPNum(&fitter->param[axis]);
  u = zVecBufNC(fitter->param[axis].knot);
  x = zVecBufNC(eq->x) + _zNURBSFitKnotVar( fitter, eq, axis, p+1 );
  step = eq->with_knot ? eq->unit : 1;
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

/* update the parameters of the i-th point according to the step of the other variables. */
static void _zNURBSFitUpdateParam(zNURBSFitter *fitter, int i, int flag, double damp, const _zNURBSFitEq *eq)
{
  int j;
  double minv[3], f[2] = { 0, 0 }, dt[2], *xp;

  _zNURBSFitEvalPoint( fitter, i, true );
  if( flag & ( ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_KNOT ) ) _zNURBSFitArm( fitter, i );
  if( flag & ZM_NURBS_FIT_KNOT ) _zNURBSFitKnotTan( fitter, eq, i );
  for( j=0; j<fitter->_basis_num; j++ ){
    xp = zVecBufNC(eq->x) + fitter->_index[j] * eq->unit;
    zRawVecCatDRC( fitter->_err, fitter->_basis[j], xp, fitter->dim );
    if( flag & ZM_NURBS_FIT_WEIGHT )
      zRawVecCatDRC( fitter->_err, fitter->_basis[j] * xp[fitter->dim], fitter->_arm+j*fitter->dim, fitter->dim );
  }
  if( flag & ZM_NURBS_FIT_KNOT )
    for( j=0; j<fitter->_knot_num; j++ )
      if( fitter->_knot_index[j] >= 0 )
        zRawVecCatDRC( fitter->_err, zVecElemNC(eq->x,fitter->_knot_index[j]), fitter->_knot_tan+j*fitter->dim, fitter->dim );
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
static bool _zNURBSFitUpdate(zNURBSFitter *fitter, int flag, double damp, _zNURBSFitEq *eq)
{
  int i, j, k;
  bool *is_fixed;
  double *xp;

  zMatZero( eq->h );
  zVecZero( eq->x );
  if( eq->knot_num > 0 ){
    zMatZero( eq->b );
    zMatZero( eq->d );
  }
  for( i=0; i<fitter->point_num; i++ )
    _zNURBSFitAddPoint( fitter, i, flag, damp, eq );
  _zNURBSFitSetDiff( fitter ); /* the coefficients are regarded as constant in the equation. */
  _zNURBSFitAddDiff( fitter, eq->unit, fitter->dim, eq->h, eq->x );
  _zNURBSFitDamp( fitter, damp, eq );
  for( i=0; i<fitter->_var_num; i++ )
    for( j=0; j<fitter->dim+(flag&ZM_NURBS_FIT_WEIGHT?1:0); j++ ){
      is_fixed = j < fitter->dim ? fitter->cp_is_fixed : fitter->weight_is_fixed;
      if( !is_fixed[fitter->_var_cp[i]] ) continue;
      _zNURBSFitFix( eq->h, i*eq->unit+j );
      zVecSetElemNC( eq->x, i*eq->unit+j, 0 );
      for( k=0; k<eq->knot_num; k++ ) zMatSetElemNC( eq->b, k, i*eq->unit+j, 0 );
    }
  if( !_zNURBSFitEqSolve( eq ) ) return false;
  if( flag & ZM_NURBS_FIT_WEIGHT )
    for( xp=zVecBufNC(eq->x)+fitter->dim, i=0; i<fitter->_var_num; i++, xp+=eq->unit )
      *xp = zLimit( *xp, -ZM_NURBS_FIT_WEIGHT_STEP_MAX, ZM_NURBS_FIT_WEIGHT_STEP_MAX );
  if( flag & ZM_NURBS_FIT_KNOT )
    for( i=0; i<fitter->param_num; i++ ) _zNURBSFitCorrectKnotStep( fitter, i, eq );
  if( flag & ZM_NURBS_FIT_PARAM ) /* the other variables before being updated are used. */
    for( i=0; i<fitter->point_num; i++ )
      _zNURBSFitUpdateParam( fitter, i, flag, damp, eq );
  for( i=0; i<fitter->cp_num; i++ ){
    xp = zVecBufNC(eq->x) + fitter->_var[i] * eq->unit;
    zRawVecAddDRC( zNURBSFitterCP(fitter,i), xp, fitter->dim );
    if( flag & ZM_NURBS_FIT_WEIGHT ) fitter->weight[i] *= exp( xp[fitter->dim] );
  }
  if( flag & ZM_NURBS_FIT_KNOT )
    for( i=0; i<fitter->param_num; i++ )
      for( j=0; j<_zNURBSFitKnotNum(fitter,i); j++ ){
        k = fitter->param[i].order + 1 + j;
        zBSplineParamKnot(&fitter->param[i],k) += zVecElemNC(eq->x,_zNURBSFitKnotVar(fitter,eq,i,k));
      }
  return true;
}

/* add a term to the coefficient matrix to make adjacent control points closer to each other. */
static void _zNURBSFitAddRidge(const zNURBSFitter *fitter, double ridge, zMat a)
{
  int i, j, n, d, v1, v2;

  n = zBSplineParamCPNum(&fitter->param[fitter->param_num-1]);
  for( i=0; i<fitter->cp_num; i++ )
    for( j=0; j<fitter->param_num; j++ ){
      d = j == 0 && fitter->param_num == 2 ? n : 1; /* distance to the next control point */
      if( d == 1 ? i % n == n - 1 : i + d >= fitter->cp_num ) continue;
      v1 = fitter->_var[i];
      v2 = fitter->_var[i+d];
      if( v1 == v2 ) continue;
      zMatElemNC(a,v1,0) += ridge;
      zMatElemNC(a,v2,0) += ridge;
      zMatElemNC(a,v1<v2?v1:v2,abs(v1-v2)) -= ridge;
    }
}

/* decompose the coefficient matrix of the linear least square method except the fixed control points. */
static bool _zNURBSFitLinearDecomp(const zNURBSFitter *fitter, const zMat a, zMat u)
{
  int i;

  zMatCopyNC( a, u );
  for( i=0; i<fitter->_var_num; i++ )
    if( fitter->cp_is_fixed[fitter->_var_cp[i]] ) _zNURBSFitFix( u, i );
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

  a = zMatAlloc( fitter->_var_num, fitter->_band );
  u = zMatAlloc( fitter->_var_num, fitter->_band );
  x = zVecAlloc( fitter->_var_num );
  if( !a || !u || !x ) goto TERMINATE;
  zRawVecZero( ( b = fitter->_cp_prev ), fitter->_var_num * fitter->dim ); /* used for the right-hand side vectors */
  for( i=0; i<fitter->point_num; i++ ){
    _zNURBSFitEvalPoint( fitter, i, false );
    for( j=0; j<fitter->_basis_num; j++ ){
      zRawVecCatDRC( b+fitter->_index[j]*fitter->dim, fitter->_basis[j], zNURBSFitterPoint(fitter,i), fitter->dim );
      for( k=j; k<fitter->_basis_num; k++ )
        zMatElemNC(a,fitter->_index[j],fitter->_index[k]-fitter->_index[j]) += fitter->_basis[j] * fitter->_basis[k];
    }
  }
  _zNURBSFitAddDiff( fitter, 1, 1, a, NULL );
  for( i=0; i<fitter->_var_num; i++ ) dmax = zMax( dmax, zMatElemNC(a,i,0) );
  for( ridge=0; !( result = _zNURBSFitLinearDecomp( fitter, a, u ) ); ridge=ridge*ZM_NURBS_FIT_DAMP_RATIO ){
    if( ridge == 0 ) ridge = ZM_NURBS_FIT_RIDGE_INIT * dmax;
    if( !( ridge < dmax ) ) break; /* including not-a-number */
    _zNURBSFitAddRidge( fitter, ridge, a );
  }
  if( !result ) goto TERMINATE;
  for( i=0; i<fitter->_var_num; i++ ){ /* move the terms of the fixed control points to the right-hand side */
    if( !fitter->cp_is_fixed[fitter->_var_cp[i]] ) continue;
    for( k=1; k<fitter->_band; k++ ){
      if( i + k < fitter->_var_num )
        zRawVecCatDRC( b+(i+k)*fitter->dim, -zMatElemNC(a,i,k), zNURBSFitterCP(fitter,fitter->_var_cp[i]), fitter->dim );
      if( k <= i )
        zRawVecCatDRC( b+(i-k)*fitter->dim, -zMatElemNC(a,i-k,k), zNURBSFitterCP(fitter,fitter->_var_cp[i]), fitter->dim );
    }
  }
  for( i=0; i<fitter->_var_num; i++ )
    if( fitter->cp_is_fixed[fitter->_var_cp[i]] ) zRawVecCopy( zNURBSFitterCP(fitter,fitter->_var_cp[i]), b+i*fitter->dim, fitter->dim );
  for( k=0; k<fitter->dim; k++ ){
    for( i=0; i<fitter->_var_num; i++ ) zVecSetElemNC( x, i, b[i*fitter->dim+k] );
    zLEBandSolveCholesky( u, x, x );
    for( i=0; i<fitter->cp_num; i++ ) fitter->cp[i*fitter->dim+k] = zVecElemNC(x,fitter->_var[i]);
  }
 TERMINATE:
  zMatFreeAtOnce( 2, a, u );
  zVecFree( x );
  return result;
}

/* save and restore the variables. */
static void _zNURBSFitSave(zNURBSFitter *fitter)
{
  int i;

  zRawVecCopy( fitter->cp, fitter->_cp_prev, fitter->cp_num * fitter->dim );
  zRawVecCopy( fitter->weight, fitter->_weight_prev, fitter->cp_num );
  zRawVecCopy( fitter->t, fitter->_t_prev, fitter->point_num * fitter->param_num );
  for( i=0; i<fitter->param_num; i++ )
    zRawVecCopy( zVecBufNC(fitter->param[i].knot), fitter->_knot_prev[i], zBSplineParamKnotNum(&fitter->param[i]) );
}
static void _zNURBSFitRestore(zNURBSFitter *fitter)
{
  int i;

  zRawVecCopy( fitter->_cp_prev, fitter->cp, fitter->cp_num * fitter->dim );
  zRawVecCopy( fitter->_weight_prev, fitter->weight, fitter->cp_num );
  zRawVecCopy( fitter->_t_prev, fitter->t, fitter->point_num * fitter->param_num );
  for( i=0; i<fitter->param_num; i++ )
    zRawVecCopy( fitter->_knot_prev[i], zVecBufNC(fitter->param[i].knot), zBSplineParamKnotNum(&fitter->param[i]) );
}

/* fit a NURBS curve or a NURBS surface to points by a NURBS fitter. */
int zNURBSFitterSolve(zNURBSFitter *fitter, int flag, double tol, int iter)
{
  int i, count = -1;
  double damp = ZM_NURBS_FIT_DAMP_INIT, e, e_prev, e_min;
  _zNURBSFitEq eq;

  if( !( fitter->reg_coeff >= 0 && zIsFinite( fitter->reg_coeff ) ) ){
    ZRUNERROR( ZM_ERR_NURBS_FIT_INVALID_REG_COEFF, fitter->reg_coeff );
    return -1;
  }
  if( !_zNURBSFitCheckParam( fitter ) || !_zNURBSFitArrange( fitter ) ) return -1;
  if( _zNURBSFitKnotNum(fitter,0) + _zNURBSFitKnotNum(fitter,1) == 0 ) flag &= ~ZM_NURBS_FIT_KNOT;
  _zNURBSFitInitParam( fitter, flag );
  if( !_zNURBSFitLinear( fitter ) ) return -1;
  if( !zIsFinite( ( e = _zNURBSFitCost( fitter ) ) ) ) return -1;
  if( !( flag & ZM_NURBS_FIT_ALL ) ) return 0; /* iteration is not required */

  if( !_zNURBSFitEqAlloc( &eq, fitter, flag ) ) goto TERMINATE;
  for( e_min=0, i=0; i<fitter->point_num*fitter->dim; i++ ) /* the order of round-off errors */
    e_min = zMax( e_min, fabs( fitter->point[i] ) );
  e_min = fitter->point_num * zSqr( zTOL * e_min );
  if( tol == 0 ) tol = ZM_NURBS_FIT_TOL_DEFAULT;
  ZM_ITER_INIT( iter );
  for( count=0; count<iter && e>e_min; count++ ){
    _zNURBSFitSave( fitter );
    e_prev = e;
    while( !_zNURBSFitUpdate( fitter, flag, damp, &eq ) || !( ( e = _zNURBSFitCost( fitter ) ) < e_prev ) ){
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
  _zNURBSFitEqFree( &eq );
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
