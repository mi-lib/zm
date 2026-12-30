#include <zm/zm_nurbs.h>

void assert_nurbs_clone(void)
{
  zNURBS src, dest;
  zSeq seq;
  zVec vs, vd;
  int num, i, k;
  const int testnum = 100;
  double xp[] = { 2.0, 3.0, 5.0, 4.0, 5.0, 7.0 };
  double yp[] = { 3.0,-1.0,-2.0, 0.0, 4.0, 1.5 };
  bool result = true;

  num = sizeof(xp) / sizeof(double);
  zListInit( &seq );
  for( i=0; i<num; i++ ){
    vs = zVecCreateList( 2, xp[i], yp[i] );
    zSeqEnqueue( &seq, vs, 1.0 );
  }
  zNURBSCreate( &src, &seq, 3 );
  zSeqFree( &seq );
  zNURBSClone( &src, &dest );

  vs = zVecAlloc( 2 );
  vd = zVecAlloc( 2 );
  for( k=0; k<testnum; k++ ){
    i = zRandI( 0, zNURBSSlice(&src) );
    zNURBSVec( &src,  zNURBSKnotSlice(&src ,i), vs );
    zNURBSVec( &dest, zNURBSKnotSlice(&dest,i), vd );
    if( !zVecMatch( vs, vd ) ) result = false;
  }
  zVecFree( vs );
  zVecFree( vd );
  zNURBSDestroy( &dest );
  zNURBSDestroy( &src );
  zAssert( zNURBSClone, result );
}

void assert_nurbs_alloc(void)
{
  zNURBS nurbs;
  int i;
  bool result;

  result = zNURBSAlloc( &nurbs, 3, 6, 2 ) && zNURBSCPNum(&nurbs) == 6 && zNURBSKnotNum(&nurbs) == 9 &&
    zNURBSKnotS(&nurbs) == 0 && zNURBSKnotE(&nurbs) == 4;
  for( i=0; result && i<zNURBSCPNum(&nurbs); i++ )
    if( zVecSize(zNURBSCP(&nurbs,i)) != 3 || !zVecIsTol( zNURBSCP(&nurbs,i), 0 ) || zNURBSWeight(&nurbs,i) != 1 ) result = false;
  zNURBSDestroy( &nurbs );
  zEchoOff();
  if( zNURBSAlloc( &nurbs, 3, 3, 3 ) || zNURBSAlloc( &nurbs, 3, 3, -1 ) ) result = false;
  zEchoOn();
  zAssert( zNURBSAlloc, result );
}

/* set interior knots at random, some of which are duplicate. */
void bspline_param_rand(zBSplineParam *param, int order, int size)
{
  int i;

  zBSplineParamAlloc( param, order, size, 0 );
  zBSplineParamKnotInit( param );
  for( i=order+1; i<size; i++ )
    zBSplineParamSetKnot( param, i, zBSplineParamKnot(param,i-1) + ( i > order+1 && zRandI(0,2) == 0 ? 0 : zRandF(0.5,1.5) ) );
  for( ; i<zBSplineParamKnotNum(param); i++ )
    zBSplineParamSetKnot( param, i, i == size ? zBSplineParamKnot(param,i-1) + 1 : zBSplineParamKnot(param,i-1) );
}

void assert_bspline_basis_all(void)
{
  zBSplineParam param;
  double basis[6], basis2[6], diff[6], t;
  int order, i, k, seg;
  const int num = 20;
  const double tol = 1.0e-12;
  bool result = true;

  for( order=0; order<=5; order++ ){
    bspline_param_rand( &param, order, order + 6 );
    for( k=0; k<=num; k++ ){ /* including the both ends */
      t = zBSplineParamKnotS(&param) + ( zBSplineParamKnotE(&param) - zBSplineParamKnotS(&param) ) * k / num;
      seg = zBSplineParamBasisAll( &param, t, basis, diff );
      if( seg != zBSplineParamSeg( &param, t ) || seg != zBSplineParamBasisAll( &param, t, basis2, NULL ) ) result = false;
      for( i=0; i<=order; i++ )
        if( !zEqual( basis[i], zBSplineParamBasis( &param, t, seg-order+i, order, seg ), tol ) || basis[i] != basis2[i] ||
            !zEqual( diff[i], order == 0 ? 0 : zBSplineParamBasisDiff( &param, t, seg-order+i, order, seg, 1 ), tol ) ) result = false;
    }
    zBSplineParamFree( &param );
  }
  zAssert( zBSplineParamBasisAll, result );
}

/* create a NURBS curve with random control points, weights and knots. The ends of knots are not clamped if
 * is_clamped is the false value. */
void nurbs_rand(zNURBS *nurbs, int dim, int size, int order, double wmax, bool is_clamped)
{
  int i;

  zNURBSAlloc( nurbs, dim, size, order );
  zBSplineParamFree( &nurbs->param );
  bspline_param_rand( &nurbs->param, order, size );
  if( !is_clamped )
    for( i=1; i<=order; i++ ){
      zNURBSSetKnot( nurbs, order-i, zNURBSKnot(nurbs,order-i+1) - zRandF(0.5,1.5) );
      zNURBSSetKnot( nurbs, size+i, zNURBSKnot(nurbs,size+i-1) + zRandF(0.5,1.5) );
    }
  for( i=0; i<size; i++ ){
    zVecRandUniform( zNURBSCP(nurbs,i), -1, 1 );
    zNURBSSetWeight( nurbs, i, zRandF(1,wmax) );
  }
}

/* the maximum distance between two NURBS curves with a common range */
double nurbs_deviation(const zNURBS *nurbs1, const zNURBS *nurbs2)
{
  zVec v1, v2;
  double t, d, d_max = 0;
  int i;
  const int num = 200;

  v1 = zVecAlloc( zVecSizeNC(zNURBSCP(nurbs1,0)) );
  v2 = zVecAlloc( zVecSizeNC(zNURBSCP(nurbs2,0)) );
  for( i=0; i<=num; i++ ){
    t = zNURBSKnotS(nurbs1) + ( zNURBSKnotE(nurbs1) - zNURBSKnotS(nurbs1) ) * i / num;
    if( ( d = zVecDist( zNURBSVec( nurbs1, t, v1 ), zNURBSVec( nurbs2, t, v2 ) ) ) > d_max ) d_max = d;
  }
  zVecFree( v1 );
  zVecFree( v2 );
  return d_max;
}

/* check if two NURBS curves have the same knots, control points and weights. */
bool nurbs_is_equal(const zNURBS *nurbs1, const zNURBS *nurbs2, double tol)
{
  int i;

  if( zNURBSCPNum(nurbs1) != zNURBSCPNum(nurbs2) || zNURBSKnotNum(nurbs1) != zNURBSKnotNum(nurbs2) ) return false;
  if( !zVecMatch( nurbs1->param.knot, nurbs2->param.knot ) ) return false;
  for( i=0; i<zNURBSCPNum(nurbs1); i++ ){
    if( fabs( zNURBSWeight(nurbs1,i) - zNURBSWeight(nurbs2,i) ) > tol ) return false;
    if( zVecDist( zNURBSCP(nurbs1,i), zNURBSCP(nurbs2,i) ) > tol ) return false;
  }
  return true;
}

/* insertion of a knot must not change the shape, and the original curve has to be recovered by deletion of
 * the knot. */
void assert_nurbs_insert_knot(void)
{
  zNURBS org, nurbs;
  int i, j, r, order, count;
  double t;
  const int num = 200;
  const double tol = 1.0e-10;
  bool result_insert = true, result_delete = true, result_weight = true;

  for( i=0; i<num; i++ ){
    order = i % 6;
    nurbs_rand( &org, 3, order + zRandI(2,8), order, i % 3 == 0 ? 1 : 3, i % 2 == 0 );
    switch( i % 5 ){ /* on an existing knot, at the ends or between knots */
    case 0:  t = zNURBSKnot( &org, zRandI(order+1,zNURBSCPNum(&org)-1) ); break;
    case 1:  t = zNURBSKnotS( &org ); break;
    case 2:  t = zNURBSKnotE( &org ); break;
    default: t = zRandF( zNURBSKnotS(&org), zNURBSKnotE(&org) );
    }
    for( count=0, j=0; j<zNURBSKnotNum(&org); j++ )
      if( zNURBSKnot(&org,j) == t ) count++;
    zNURBSClone( &org, &nurbs );
    zEchoOff();
    r = zNURBSInsertKnot( &nurbs, t );
    zEchoOn();
    if( count >= ( order > 0 ? order : 1 ) ){ /* not to be inserted */
      if( r != -1 || !nurbs_is_equal( &org, &nurbs, 0 ) ) result_insert = false;
    } else{
      if( r < 0 || zNURBSKnot(&nurbs,r) != t || zNURBSCPNum(&nurbs) != zNURBSCPNum(&org) + 1 ||
          zNURBSKnotNum(&nurbs) != zNURBSKnotNum(&org) + 1 ||
          zNURBSKnotS(&nurbs) != zNURBSKnotS(&org) || zNURBSKnotE(&nurbs) != zNURBSKnotE(&org) ) result_insert = false;
      for( j=1; j<zNURBSKnotNum(&nurbs); j++ )
        if( zNURBSKnot(&nurbs,j) < zNURBSKnot(&nurbs,j-1) ) result_insert = false;
      if( nurbs_deviation( &org, &nurbs ) > tol ) result_insert = false;
      if( i % 3 == 0 )
        for( j=0; j<zNURBSCPNum(&nurbs); j++ )
          if( zNURBSWeight(&nurbs,j) != 1 ) result_weight = false;
      if( !zNURBSDeleteKnot( &nurbs, r, tol ) || !nurbs_is_equal( &org, &nurbs, tol ) ) result_delete = false;
      if( i % 3 == 0 )
        for( j=0; j<zNURBSCPNum(&nurbs); j++ )
          if( zNURBSWeight(&nurbs,j) != 1 ) result_weight = false;
    }
    zNURBSDestroy( &org );
    zNURBSDestroy( &nurbs );
  }
  zAssert( zNURBSInsertKnot, result_insert );
  zAssert( zNURBSInsertKnot + zNURBSDeleteKnot (recovery), result_delete );
  zAssert( zNURBSInsertKnot + zNURBSDeleteKnot (common weights), result_weight );
}

/* A knot has to be deleted if any deviation is accepted, and must not be if the tolerance is less than the
 * actual deviation. */
void assert_nurbs_delete_knot(void)
{
  zNURBS org, nurbs, nurbs2;
  int i, j, k, order, count;
  double d;
  const int num = 200;
  bool result = true, result_tol = true;

  for( i=0; i<num; i++ ){
    order = i % 6;
    nurbs_rand( &org, 3, order + zRandI(2,8), order, i % 3 == 0 ? 1 : 1.5, i % 2 == 0 );
    j = zRandI( order+1, zNURBSCPNum(&org)-1 );
    zNURBSClone( &org, &nurbs );
    zNURBSClone( &org, &nurbs2 );
    if( zNURBSDeleteKnot( &nurbs, j, HUGE_VAL ) ){
      if( zNURBSCPNum(&nurbs) != zNURBSCPNum(&org) - 1 || zNURBSKnotNum(&nurbs) != zNURBSKnotNum(&org) - 1 ||
          zNURBSKnotS(&nurbs) != zNURBSKnotS(&org) || zNURBSKnotE(&nurbs) != zNURBSKnotE(&org) ) result = false;
      for( count=0, k=0; k<zNURBSKnotNum(&org); k++ )
        if( zNURBSKnot(&org,k) == zNURBSKnot(&org,j) ) count++;
      if( count <= order ){ /* continuous at the knot */
        d = nurbs_deviation( &org, &nurbs );
        if( zNURBSDeleteKnot( &nurbs2, j, 0.999*d ) || !nurbs_is_equal( &org, &nurbs2, 0 ) ) result_tol = false;
        if( i % 3 == 0 && !zNURBSDeleteKnot( &nurbs2, j, 100*d ) ) result_tol = false; /* not too conservative */
      }
    } else{
      if( i % 3 == 0 ) result = false; /* only failed due to weights */
    }
    zNURBSDestroy( &org );
    zNURBSDestroy( &nurbs );
    zNURBSDestroy( &nurbs2 );
  }
  zAssert( zNURBSDeleteKnot, result );
  zAssert( zNURBSDeleteKnot (tolerance), result_tol );
}

void assert_nurbs_insert_delete_knot_invalid(void)
{
  zNURBS org, nurbs;
  const int order = 3;
  const int size = 8;
  bool result = true;

  nurbs_rand( &org, 2, size, order, 2, true );
  zNURBSClone( &org, &nurbs );
  zEchoOff();
  if( zNURBSInsertKnot( &nurbs, zNURBSKnotS(&nurbs) - 0.1 ) != -1 ) result = false;
  if( zNURBSInsertKnot( &nurbs, zNURBSKnotE(&nurbs) + 0.1 ) != -1 ) result = false;
  if( zNURBSDeleteKnot( &nurbs, -1, HUGE_VAL ) ) result = false;
  if( zNURBSDeleteKnot( &nurbs, order, HUGE_VAL ) ) result = false;
  if( zNURBSDeleteKnot( &nurbs, size, HUGE_VAL ) ) result = false;
  zEchoOn();
  if( zNURBSDeleteKnot( &nurbs, order+1, -1 ) ) result = false;
  if( !nurbs_is_equal( &org, &nurbs, 0 ) ) result = false;
  zNURBSSetWeight( &nurbs, order+1, -1 );
  if( zNURBSDeleteKnot( &nurbs, order+1, HUGE_VAL ) || zNURBSCPNum(&nurbs) != size ) result = false;
  zNURBSDestroy( &org );
  zNURBSDestroy( &nurbs );
  zAssert( zNURBSInsertKnot + zNURBSDeleteKnot (invalid cases), result );
}

/* control points of a surface have to be updated in the same way with those of each curve. */
void assert_bspline_insert_delete_knot_surface(void)
{
  zBSplineParam param, param_new, param_curve;
  double *cp, *cp_new, *cp_curve, t;
  int i, j, k, l, r, order, size;
  const int num = 50;
  const int cp_num = 4;
  const int dim = 4;
  const double tol = 1.0e-10;
  bool ret, result = true;

  for( i=0; i<num; i++ ){
    order = i % 6;
    size = order + zRandI(2,8);
    bspline_param_rand( &param, order, size );
    cp = zAlloc( double, (size+1)*cp_num*dim );
    cp_curve = zAlloc( double, (size+1)*dim );
    for( j=0; j<size*cp_num*dim; j++ )
      cp[j] = j % dim == dim-1 ? zRandF(1,1.2) : zRandF(-1,1);
    cp_new = zAlloc( double, (size+1)*cp_num*dim );
    memcpy( cp_new, cp, sizeof(double)*size*cp_num*dim );
    zBSplineParamClone( &param, &param_new );
    t = zRandF( zBSplineParamKnotS(&param), zBSplineParamKnotE(&param) );
    r = i % 2 == 0 ? -1 : zRandI( order+1, size-1 ); /* the knot to be deleted if not negative */
    ret = r < 0 ? zBSplineParamInsertKnot( &param_new, t, cp_new, cp_num, dim ) >= 0 :
                  zBSplineParamDeleteKnot( &param_new, r, cp_new, cp_num, dim, HUGE_VAL );
    if( r < 0 && !ret ) result = false;
    for( l=0; ret && l<cp_num; l++ ){
      zBSplineParamClone( &param, &param_curve );
      for( j=0; j<size; j++ ) memcpy( cp_curve + j*dim, cp + (j*cp_num+l)*dim, sizeof(double)*dim );
      if( r < 0 )
        zBSplineParamInsertKnot( &param_curve, t, cp_curve, 1, dim );
      else
        zBSplineParamDeleteKnot( &param_curve, r, cp_curve, 1, dim, HUGE_VAL );
      if( zBSplineParamKnotNum(&param_curve) != zBSplineParamKnotNum(&param_new) ||
          !zVecMatch( param_new.knot, param_curve.knot ) ) result = false;
      for( j=0; result && j<zBSplineParamCPNum(&param_new); j++ )
        for( k=0; k<dim; k++ )
          if( fabs( cp_new[(j*cp_num+l)*dim+k] - cp_curve[j*dim+k] ) > tol ) result = false;
      zBSplineParamFree( &param_curve );
    }
    zBSplineParamFree( &param_new );
    free( cp_new );
    zBSplineParamFree( &param );
    free( cp );
    free( cp_curve );
  }
  zAssert( zBSplineParamInsertKnot + zBSplineParamDeleteKnot (surface), result );
}

/* create a random NURBS curve, and points on it. */
void nurbs_fit_rand(zNURBS *nurbs, int dim, int size, int order, double wmax, zVecArray *point, zVec t)
{
  int i, n;

  zNURBSAlloc( nurbs, dim, size, order );
  for( i=0; i<size; i++ ){
    zVecRandUniform( zNURBSCP(nurbs,i), -1, 1 );
    zVecSetElemNC( zNURBSCP(nurbs,i), 0, i + zRandF(-0.3,0.3) ); /* to avoid hairpin curves, on which a point can be trapped in the opposite side */
    zNURBSSetWeight( nurbs, i, zRandF(1,wmax) );
  }
  n = zVecSizeNC(t);
  zVecArrayAlloc( point, dim, n );
  for( i=0; i<n; i++ ){
    zVecSetElemNC( t, i, zNURBSKnotS(nurbs) + ( zNURBSKnotE(nurbs) - zNURBSKnotS(nurbs) ) * i / ( n - 1 ) );
    zNURBSVec( nurbs, zVecElemNC(t,i), *zArrayElemNC(point,i) );
  }
}

/* sum of the squared distances */
double nurbs_fit_eval(const zNURBS *nurbs, const zVecArray *point, const zVec t)
{
  int i;
  double e = 0;
  zVec v;

  v = zVecAlloc( zVecSizeNC(zNURBSCP(nurbs,0)) );
  for( i=0; i<zArraySize(point); i++ )
    e += zVecSqrDist( zNURBSVec( nurbs, zVecElemNC(t,i), v ), *zArrayElemNC(point,i) );
  zVecFree( v );
  return e;
}

/* disturb variables. */
void nurbs_fit_disturb(zNURBS *nurbs, zVec t, int flag)
{
  int i;

  for( i=0; i<zNURBSCPNum(nurbs); i++ ){
    zVecRandUniform( zNURBSCP(nurbs,i), -100, 100 ); /* not to be referred */
    if( flag & ZM_NURBS_FIT_WEIGHT ) zNURBSWeight(nurbs,i) *= zRandF(0.8,1.2);
  }
  if( flag & ZM_NURBS_FIT_KNOT )
    for( i=nurbs->param.order+1; i<zNURBSCPNum(nurbs); i++ )
      zNURBSSetKnot( nurbs, i, zNURBSKnot(nurbs,i) + zRandF(-0.1,0.1) );
  if( flag & ZM_NURBS_FIT_PARAM )
    for( i=1; i<zVecSizeNC(t)-1; i++ )
      zVecElemNC(t,i) += zRandF(-0.1,0.1) * ( zNURBSKnotE(nurbs) - zNURBSKnotS(nurbs) ) / zVecSizeNC(t);
}

/* points on a curve have to be recovered for any combinations of variables from a guess close to the answer. */
void assert_nurbs_fit_recover(void)
{
  zNURBS nurbs, nurbs2;
  zVecArray point;
  zVec t, t2;
  int flag, dim, ret;
  double e;
  const double tol = 1.0e-10; /* sum of the squared distances */
  bool result = true, result_cp;

  for( flag=0; flag<8; flag++ )
    for( dim=2; dim<=3; dim++ ){
      t = zVecAlloc( 50 );
      nurbs_fit_rand( &nurbs, dim, 8, 3, 2, &point, t );
      zNURBSClone( &nurbs, &nurbs2 );
      t2 = zVecClone( t );
      nurbs_fit_disturb( &nurbs2, t2, flag );
      ret = zNURBSFit( &nurbs2, &point, t2, flag, 1.0e-6, 1000 );
      if( ret < 0 || !( ( e = nurbs_fit_eval( &nurbs2, &point, t2 ) ) < tol ) ){
        eprintf( "flag = %d, dimension = %d: count = %d, error = %g\n", flag, dim, ret, ret < 0 ? 0 : e );
        result = false;
      }
      if( flag == 0 ){
        for( result_cp=ret==0, ret=0; ret<zNURBSCPNum(&nurbs); ret++ )
          if( !zVecEqual( zNURBSCP(&nurbs,ret), zNURBSCP(&nurbs2,ret), 1.0e-10 ) ) result_cp = false;
        if( !result_cp ) result = false;
      }
      zNURBSDestroy( &nurbs );
      zNURBSDestroy( &nurbs2 );
      zVecArrayFree( &point );
      zVecFreeAtOnce( 2, t, t2 );
    }
  zAssert( zNURBSFit (recovery), result );
}

/* the error at the answer for noisy points has to be locally minimum with respect to the variables to be
 * optimized, and the others have to be unchanged. If two or more of the weights, the parameters and
 * the knots are optimized, only the decrease of the error is checked, since they can diverge to fit to
 * noise. */
void assert_nurbs_fit_optimality(void)
{
  zNURBS nurbs, nurbs2;
  zVecArray point;
  zVec t, t2;
  int flag, i, j, ret;
  double e, ep, em, *var, org, g, h, gmax;
  const double d = 1.0e-4;
  const double tol = 1.0e-4; /* tolerance of the relative decrease expected from the gradient and the curvature */
  bool result = true, result_fixed = true, diverge;

  for( flag=0; flag<8; flag++ ){
    diverge = flag != 0 && flag != ZM_NURBS_FIT_WEIGHT && flag != ZM_NURBS_FIT_PARAM && flag != ZM_NURBS_FIT_KNOT;
    t = zVecAlloc( 50 );
    nurbs_fit_rand( &nurbs, 2, 8, 3, 1, &point, t );
    for( i=0; i<50; i++ )
      for( j=0; j<2; j++ ) zVecArrayElem(&point,i,j) += zRandF(-0.05,0.05);
    zNURBSClone( &nurbs, &nurbs2 );
    t2 = zVecClone( t );
    ret = zNURBSFit( &nurbs2, &point, t2, flag, 1.0e-12, diverge ? 100 : 10000 );
    e = nurbs_fit_eval( &nurbs2, &point, t2 );
    if( ret < 0 || e > nurbs_fit_eval( &nurbs, &point, t ) ) result = false;
    for( gmax=0, i=0; i<8*3+50+4 && !diverge; i++ ){
      if( i < 16 )
        var = &zVecElemNC(zNURBSCP(&nurbs2,i/2),i%2);
      else
      if( i < 24 ){
        if( !( flag & ZM_NURBS_FIT_WEIGHT ) ) continue;
        var = &zNURBSWeight(&nurbs2,i-16);
      } else
      if( i >= 74 ){
        if( !( flag & ZM_NURBS_FIT_KNOT ) ) continue;
        var = &zNURBSKnot(&nurbs2,i-70);
        if( var[0] - var[-1] < 10 * d || var[1] - var[0] < 10 * d ) continue; /* multiplexed */
      } else{
        if( !( flag & ZM_NURBS_FIT_PARAM ) || i == 24 || i == 73 ) continue;
        var = &zVecElemNC(t2,i-24);
      }
      org = *var;
      h = i >= 16 && i < 24 ? d * org : d;
      *var = org + h; ep = nurbs_fit_eval( &nurbs2, &point, t2 );
      *var = org - h; em = nurbs_fit_eval( &nurbs2, &point, t2 );
      *var = org;
      g = 0.5 * ( ep - em );
      h = ep + em - 2 * e;
      if( h > 0 ) gmax = zMax( gmax, 0.5 * g * g / h / e ); /* expected decrease */
    }
    if( gmax > tol ){
      eprintf( "flag = %d: count = %d, possible relative decrease = %g\n", flag, ret, gmax );
      result = false;
    }
    if( !( flag & ZM_NURBS_FIT_PARAM ) && !zVecMatch( t, t2 ) ) result_fixed = false;
    if( zVecElemNC(t,0) != zVecElemNC(t2,0) || zVecElemNC(t,49) != zVecElemNC(t2,49) ) result_fixed = false;
    for( i=0; i<zNURBSKnotNum(&nurbs); i++ )
      if( ( !( flag & ZM_NURBS_FIT_KNOT ) || i <= 3 || i >= 8 ) && zNURBSKnot(&nurbs,i) != zNURBSKnot(&nurbs2,i) ) result_fixed = false;
    for( i=0; i<8; i++ ){
      if( !( flag & ZM_NURBS_FIT_WEIGHT ) && zNURBSWeight(&nurbs,i) != zNURBSWeight(&nurbs2,i) ) result_fixed = false;
    }
    zNURBSDestroy( &nurbs );
    zNURBSDestroy( &nurbs2 );
    zVecArrayFree( &point );
    zVecFreeAtOnce( 2, t, t2 );
  }
  zAssert( zNURBSFit (optimality), result );
  zAssert( zNURBSFit (fixed variables), result_fixed );
}

/* create points on a helix. */
void nurbs_fit_helix(zVecArray *point, int num)
{
  int i;
  double s;

  zVecArrayAlloc( point, 3, num );
  for( i=0; i<num; i++ ){
    s = num == 1 ? 0 : (double)i / ( num - 1 );
    zVecSetElemList( *zArrayElemNC(point,i), cos(4*zPI*s), sin(4*zPI*s), 1.5*s );
  }
}

void assert_nurbs_fit_helix(void)
{
  zNURBS nurbs;
  zVecArray point;
  zVec t, t0;
  const int flag[] = { 0, ZM_NURBS_FIT_PARAM, ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_PARAM };
  const double e_max[] = { 1.6e-2, 1.6e-3, 1.0e-4 };
  int i, ret;
  double e[3], tn;
  bool result = true, result_null = true, result_chord;

  nurbs_fit_helix( &point, 30 );
  t = zVecAlloc( 30 );
  t0 = zVecAlloc( 30 );
  zNURBSAlloc( &nurbs, 3, 10, 3 );
  zNURBSKnotScale( &nurbs, -1, 2 );
  result_chord = zNURBSChordLengthParam( &nurbs, &point, t0 ) == t0 && zVecElemNC(t0,0) == -1 && zVecElemNC(t0,29) == 2;
  for( i=0; i<30; i++ )
    if( !zEqual( zVecElemNC(t0,i), -1 + 3.0 * i / 29, 1.0e-10 ) ) result_chord = false; /* constant speed */
  for( i=0; i<3; i++ ){
    zVecCopy( t0, t );
    ret = zNURBSFit( &nurbs, &point, t, flag[i], 1.0e-6, 0 );
    e[i] = nurbs_fit_eval( &nurbs, &point, t );
    if( ret < 0 || e[i] > e_max[i] ){
      eprintf( "flag = %d: count = %d, error = %g\n", flag[i], ret, e[i] );
      result = false;
    }
  }
  /* without parameters */
  zVecCopy( t0, t );
  zNURBSFit( &nurbs, &point, NULL, flag[0], 0, 0 );
  tn = nurbs_fit_eval( &nurbs, &point, t0 );
  zNURBSFit( &nurbs, &point, t, flag[0], ZM_NURBS_FIT_TOL_DEFAULT, 0 ); /* same with the case of tol = 0 */
  if( nurbs_fit_eval( &nurbs, &point, t0 ) != tn || !zVecMatch( t, t0 ) ) result_null = false;
  zNURBSDestroy( &nurbs );
  zVecArrayFree( &point );
  zVecFreeAtOnce( 2, t, t0 );
  zAssert( zNURBSChordLengthParam, result_chord );
  zAssert( zNURBSFit (helix), result );
  zAssert( zNURBSFit (automatic parameters), result_null );
}

void assert_nurbs_fit_fix_end(void)
{
  zNURBS nurbs;
  zVecArray point;
  zVec t;
  int flag, i, j, ret;
  double e, e2;
  const double d = 1.0e-3;
  bool result = true, result_opt = true;

  for( flag=0; flag<8; flag++ ){
    t = zVecAlloc( 30 );
    nurbs_fit_helix( &point, 30 );
    for( i=0; i<30; i++ )
      for( j=0; j<3; j++ ) zVecArrayElem(&point,i,j) += zRandF(-0.05,0.05);
    zNURBSAlloc( &nurbs, 3, 10, 3 );
    zNURBSChordLengthParam( &nurbs, &point, t );
    ret = zNURBSFit( &nurbs, &point, t, flag | ZM_NURBS_FIT_FIX_END, 1.0e-6, 100 );
    if( ret < 0 || !zVecMatch( zNURBSCP(&nurbs,0), *zArrayElemNC(&point,0) ) ||
        !zVecMatch( zNURBSCP(&nurbs,9), *zArrayElemNC(&point,29) ) ) result = false;
    e = nurbs_fit_eval( &nurbs, &point, t );
    if( flag == 0 ) /* the other control points are optimal */
      for( i=1; i<9; i++ )
        for( j=0; j<6; j++ ){
          zVecElemNC(zNURBSCP(&nurbs,i),j/2) += j % 2 == 0 ? d : -d;
          e2 = nurbs_fit_eval( &nurbs, &point, t );
          zVecElemNC(zNURBSCP(&nurbs,i),j/2) -= j % 2 == 0 ? d : -d;
          if( e2 <= e ) result_opt = false;
        }
    zNURBSDestroy( &nurbs );
    zVecArrayFree( &point );
    zVecFree( t );
  }
  /* unclamped knots */
  nurbs_fit_helix( &point, 30 );
  zNURBSAlloc( &nurbs, 3, 10, 3 );
  for( i=0; i<zNURBSKnotNum(&nurbs); i++ ) zNURBSSetKnot( &nurbs, i, i );
  zEchoOff();
  if( zNURBSFit( &nurbs, &point, NULL, ZM_NURBS_FIT_FIX_END, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  if( zNURBSFit( &nurbs, &point, NULL, 0, 0, 0 ) != 0 ) result = false;
  zNURBSDestroy( &nurbs );
  zVecArrayFree( &point );
  zAssert( zNURBSFit (fixed ends), result );
  zAssert( zNURBSFit (fixed ends, optimality), result_opt );
}

/* three sides of a square, where knots have to be multiplexed at the corners */
void assert_nurbs_fit_corner(void)
{
  zNURBS nurbs;
  zVecArray point;
  double s, e;
  int order, i, j, k, ret;
  bool result = true, result_knot = true;

  zVecArrayAlloc( &point, 2, 61 );
  for( i=0; i<61; i++ ){
    s = i / 20.0;
    zVecSetElemList( *zArrayElemNC(&point,i), zLimit(s-1,0,1), s < 1 ? s : zMin(3-s,1) );
  }
  for( order=1; order<=4; order++ )
    for( k=0; k<2; k++ ){
      zNURBSAlloc( &nurbs, 2, 3*order+3, order );
      if( k == 1 ) /* from almost multiplexed knots */
        for( i=order+1; i<3*order+3; i++ )
          zNURBSSetKnot( &nurbs, i, zNURBSKnotE(&nurbs) * ( 0.4 + 1.0e-6 * i ) );
      ret = zNURBSFit( &nurbs, &point, NULL, ZM_NURBS_FIT_KNOT, 1.0e-6, 0 );
      for( e=0, i=1; i<zNURBSKnotNum(&nurbs); i++ )
        if( zNURBSKnot(&nurbs,i) < zNURBSKnot(&nurbs,i-1) ) result_knot = false;
      for( i=order+1; i<=3*order+3; i++ ) /* the first and the last are the cases of the ends */
        if( zNURBSKnot(&nurbs,i) <= zNURBSKnot(&nurbs,i-order) ) result_knot = false;
      if( ret < 0 ) result = false;
      if( k == 0 ){
        zVec t, v;
        t = zVecAlloc( 61 );
        v = zVecAlloc( 2 );
        zNURBSChordLengthParam( &nurbs, &point, t );
        e = nurbs_fit_eval( &nurbs, &point, t );
        for( j=0; order==3 && j<3; j++ ) /* two triplet knots */
          if( !zEqual( zNURBSKnot(&nurbs,5+j), zNURBSKnotE(&nurbs)/3, 1.0e-3 ) ||
              !zEqual( zNURBSKnot(&nurbs,8+j), zNURBSKnotE(&nurbs)*2/3, 1.0e-3 ) ) result = false;
        if( order == 3 && e > 1.0e-10 ) result = false;
        zVecFreeAtOnce( 2, t, v );
      }
      if( !result || !result_knot ){
        eprintf( "order = %d, case %d: count = %d, error = %g\n", order, k, ret, e );
        zVecPrint( nurbs.param.knot );
      }
      zNURBSDestroy( &nurbs );
    }
  zVecArrayFree( &point );
  zAssert( zNURBSFit (corners), result );
  zAssert( zNURBSFit (order and multiplicity of knots), result_knot );
}

/* discontinuous points, to which knots tend to be multiplexed more than the order */
void assert_nurbs_fit_jump(void)
{
  zNURBS nurbs;
  zVecArray point;
  zVec t;
  const int jump[] = { 1, 30, 60 };
  int order, i, k, ret;
  bool result = true;

  t = zVecAlloc( 61 );
  zVecArrayAlloc( &point, 1, 61 );
  for( order=1; order<=4; order++ )
    for( k=0; k<3; k++ ){
      zNURBSAlloc( &nurbs, 1, order+6, order );
      for( i=0; i<61; i++ ){
        zVecSetElemNC( t, i, zNURBSKnotE(&nurbs) * i / 60 );
        zVecArrayElem(&point,i,0) = i < jump[k] ? 0 : 1;
      }
      ret = zNURBSFit( &nurbs, &point, t, ZM_NURBS_FIT_KNOT, 1.0e-12, 1000 );
      if( ret < 0 || !zIsFinite( nurbs_fit_eval( &nurbs, &point, t ) ) ) result = false;
      for( i=order+1; i<=order+6; i++ )
        if( zNURBSKnot(&nurbs,i) < zNURBSKnot(&nurbs,i-1) || zNURBSKnot(&nurbs,i) <= zNURBSKnot(&nurbs,i-order) ) result = false;
      zNURBSDestroy( &nurbs );
    }
  zVecFree( t );
  zVecArrayFree( &point );
  zAssert( zNURBSFit (discontinuous points), result );
}

/* the case that the control points are not uniquely determined */
void assert_nurbs_fit_lack(void)
{
  zNURBS nurbs;
  zVecArray point;
  zVec t;
  const int num[] = { 1, 2, 5, 20 };
  int i, j, flag, ret;
  double e;
  bool result = true;

  for( i=0; i<4; i++ )
    for( flag=0; flag<8; flag++ ){
      nurbs_fit_helix( &point, num[i] );
      t = zVecAlloc( num[i] );
      zNURBSAlloc( &nurbs, 3, 20, 3 );
      zNURBSChordLengthParam( &nurbs, &point, t );
      if( num[i] == 20 ) /* points only on the first half */
        zVecMulDRC( t, 0.5 );
      ret = zNURBSFit( &nurbs, &point, t, flag, 1.0e-6, 100 );
      if( ret < 0 || !( ( e = nurbs_fit_eval( &nurbs, &point, t ) ) < ( num[i] == 20 ? 1.0e-2 : 1.0e-10 ) ) ){
        eprintf( "number of points = %d, flag = %d: count = %d, error = %g\n", num[i], flag, ret, e );
        result = false;
      }
      for( j=0; j<20; j++ ) /* no control points are far away */
        if( !( zVecNorm( zNURBSCP(&nurbs,j) ) < 10 ) ){
          eprintf( "number of points = %d, flag = %d: norm of control point = %g\n", num[i], flag, zVecNorm( zNURBSCP(&nurbs,j) ) );
          result = false;
        }
      zNURBSDestroy( &nurbs );
      zVecArrayFree( &point );
      zVecFree( t );
    }
  zAssert( zNURBSFit (lack of points), result );
}

void assert_nurbs_fit_invalid(void)
{
  zNURBS nurbs;
  zVecArray point, empty;
  zVec t, t_short;
  bool result = true;

  nurbs_fit_helix( &point, 30 );
  zArrayInit( &empty );
  t = zVecAlloc( 30 );
  t_short = zVecAlloc( 29 );
  zNURBSAlloc( &nurbs, 3, 10, 3 );
  zEchoOff();
  if( zNURBSFit( &nurbs, &empty, NULL, 0, 0, 0 ) != -1 ) result = false;
  if( zNURBSFit( &nurbs, &point, t_short, 0, 0, 0 ) != -1 ) result = false;
  if( zNURBSChordLengthParam( &nurbs, &empty, t ) || zNURBSChordLengthParam( &nurbs, &point, t_short ) ) result = false;
  zVecSetElemNC( t, 10, 100 ); /* out of range */
  if( zNURBSFit( &nurbs, &point, t, 0, 0, 0 ) != -1 ) result = false;
  zVecSetElemNC( t, 10, 0 );
  zVecArrayElem(&point,3,1) = NAN;
  if( zNURBSFit( &nurbs, &point, t, ZM_NURBS_FIT_PARAM, 0, 0 ) != -1 ) result = false;
  if( !zVecIsTol( zNURBSCP(&nurbs,0), 0 ) ) result = false; /* not modified */
  zNURBSDestroy( &nurbs );
  zNURBSAlloc( &nurbs, 2, 10, 3 );
  if( zNURBSFit( &nurbs, &point, NULL, 0, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  zNURBSDestroy( &nurbs );
  zVecArrayFree( &point );
  zVecFreeAtOnce( 2, t, t_short );
  zAssert( zNURBSFit (invalid cases), result );
}

/* fitting of a surface */
void assert_nurbs_fit_surface(void)
{
  zNURBSFitter org, prob;
  zBSplineParam param[2];
  int flag, i, j, k, ret;
  double e, *t;
  bool result = true;

  zBSplineParamAlloc( &param[0], 3, 6, 0 );
  zBSplineParamAlloc( &param[1], 2, 5, 0 );
  zBSplineParamKnotInit( &param[0] );
  zBSplineParamKnotInit( &param[1] );
  for( flag=0; flag<8; flag++ ){
    zNURBSFitterAlloc( &org, &param[0], &param[1], 3, 400 );
    zNURBSFitterAlloc( &prob, &param[0], &param[1], 3, 400 );
    for( k=0, i=0; i<6; i++ )
      for( j=0; j<5; j++, k++ ){
        org.cp[k*3  ] = i + zRandF(-0.3,0.3);
        org.cp[k*3+1] = j + zRandF(-0.3,0.3);
        org.cp[k*3+2] = zRandF(-1,1);
        org.weight[k] = zRandF(1,2);
        prob.weight[k] = org.weight[k] * ( flag & ZM_NURBS_FIT_WEIGHT ? zRandF(0.9,1.1) : 1 );
      }
    memcpy( prob.cp, org.cp, sizeof(double)*90 );
    for( k=0, i=0; i<20; i++ )
      for( j=0; j<20; j++, k++ ){
        org.t[k*2  ] = zBSplineParamKnotE(&param[0]) * i / 19;
        org.t[k*2+1] = zBSplineParamKnotE(&param[1]) * j / 19;
        t = &prob.t[k*2];
        t[0] = org.t[k*2  ] + ( ( flag & ZM_NURBS_FIT_PARAM ) && i > 0 && i < 19 ? zRandF(-0.01,0.01) : 0 );
        t[1] = org.t[k*2+1] + ( ( flag & ZM_NURBS_FIT_PARAM ) && j > 0 && j < 19 ? zRandF(-0.01,0.01) : 0 );
      }
    /* points on the original surface are the errors from the origin */
    for( k=0; k<400; k++ ){
      double den = 0, b, p[3] = { 0, 0, 0 }, b0[4], b1[3];
      int s0, s1, l;
      s0 = zBSplineParamBasisAll( &param[0], org.t[k*2  ], b0, NULL );
      s1 = zBSplineParamBasisAll( &param[1], org.t[k*2+1], b1, NULL );
      for( i=0; i<4; i++ )
        for( j=0; j<3; j++ ){
          l = ( s0 - 3 + i ) * 5 + s1 - 2 + j;
          den += ( b = org.weight[l] * b0[i] * b1[j] );
          zRawVecCatDRC( p, b, &org.cp[l*3], 3 );
        }
      for( i=0; i<3; i++ ) prob.point[k*3+i] = p[i] / den;
    }
    if( flag & ZM_NURBS_FIT_KNOT )
      for( k=0; k<2; k++ )
        for( i=param[k].order+1; i<zBSplineParamCPNum(&param[k]); i++ )
          zBSplineParamKnot(&prob.param[k],i) += zRandF(-0.1,0.1);
    ret = zNURBSFitterSolve( &prob, flag, 1.0e-6, 200 );
    if( ret < 0 || !( ( e = zNURBSFitterEval( &prob ) ) < 1.0e-9 ) ){
      eprintf( "flag = %d: count = %d, error = %g\n", flag, ret, e );
      result = false;
    }
    zNURBSFitterFree( &org );
    zNURBSFitterFree( &prob );
  }
  zBSplineParamFree( &param[0] );
  zBSplineParamFree( &param[1] );
  zAssert( zNURBSFitterSolve (surface), result );
}

/* fitting of a surface to points only on a side of it, where the other control points are connected to the
 * adjacent ones. Since the points are symmetric along the first axis, so have to be the control points. */
void assert_nurbs_fit_surface_lack(void)
{
  zNURBSFitter prob;
  zBSplineParam param[2];
  int i, j, k, ret;
  double e;
  bool result;

  zBSplineParamAlloc( &param[0], 3, 9, 0 );
  zBSplineParamAlloc( &param[1], 2, 7, 0 );
  zBSplineParamKnotInit( &param[0] );
  zBSplineParamKnotInit( &param[1] );
  zNURBSFitterAlloc( &prob, &param[0], &param[1], 3, 100 );
  for( k=0, i=0; i<10; i++ )
    for( j=0; j<10; j++, k++ ){
      prob.t[k*2  ] = zBSplineParamKnotE(&param[0]) * i / 9;
      prob.t[k*2+1] = 1.9 * j / 9;
      prob.point[k*3  ] = i;
      prob.point[k*3+1] = j;
      prob.point[k*3+2] = 5;
    }
  result = true;
  ret = zNURBSFitterSolve( &prob, 0, 0, 0 );
  if( ret != 0 || !( ( e = zNURBSFitterEval( &prob ) ) < 1.0e-9 ) ) result = false;
  if( !result ) eprintf( "count = %d, error = %g\n", ret, ret < 0 ? 0 : e );
  for( i=0; i<63; i++ )
    if( !zEqual( prob.cp[i*3] + prob.cp[((8-i/7)*7+i%7)*3], 9, 1.0e-6 ) || !zEqual( prob.cp[i*3+2], 5, 1.0e-6 ) ||
        fabs(prob.cp[i*3+1]) > 20 ){
      eprintf( "control point #%d: %g %g %g\n", i, prob.cp[i*3], prob.cp[i*3+1], prob.cp[i*3+2] );
      result = false;
    }
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param[0] );
  zBSplineParamFree( &param[1] );
  zAssert( zNURBSFitterSolve (surface, lack of points), result );
}

/* fitting of a folded surface like a part of a box, where knots have to be multiplexed at the ridges */
void assert_nurbs_fit_surface_ridge(void)
{
  zNURBSFitter prob;
  zBSplineParam param[2];
  int i, j, k, ret;
  double s[2], e, *u;
  bool result = true;
  const int num = 31;

  zBSplineParamAlloc( &param[0], 3, 12, 0 );
  zBSplineParamAlloc( &param[1], 2, 6, 0 );
  zBSplineParamKnotInit( &param[0] );
  zBSplineParamKnotInit( &param[1] );
  zNURBSFitterAlloc( &prob, &param[0], &param[1], 3, num*num );
  for( k=0, i=0; i<num; i++ )
    for( j=0; j<num; j++, k++ ){
      s[0] = (double)i / ( num - 1 );
      s[1] = (double)j / ( num - 1 );
      zNURBSFitterParam(&prob,k)[0] = zBSplineParamKnotE(&param[0]) * s[0];
      zNURBSFitterParam(&prob,k)[1] = zBSplineParamKnotE(&param[1]) * s[1];
      s[0] *= 3;
      zNURBSFitterPoint(&prob,k)[0] = zLimit( s[0]-1, 0, 1 );
      zNURBSFitterPoint(&prob,k)[1] = zMin( zMin( s[0], 3-s[0] ), 1 );
      zNURBSFitterPoint(&prob,k)[2] = fabs( s[1] - 0.4 );
    }
  /* fixed control points are not moved */
  prob.cp_is_fixed[0] = true;
  zRawVecCopy( prob.point, prob.cp, 3 );
  ret = zNURBSFitterSolve( &prob, ZM_NURBS_FIT_KNOT, 1.0e-6, 200 );
  if( ret < 0 || !( ( e = zNURBSFitterEval( &prob ) ) < 1.0e-10 ) ){
    eprintf( "count = %d, error = %g\n", ret, ret < 0 ? 0 : e );
    result = false;
  }
  if( memcmp( prob.point, prob.cp, sizeof(double)*3 ) != 0 ) result = false;
  u = zVecBufNC(prob.param[0].knot);
  for( i=0; i<3; i++ )
    if( !zEqual( u[5+i], 3, 1.0e-3 ) || !zEqual( u[8+i], 6, 1.0e-3 ) ) result = false;
  for( k=0; k<2; k++ ){
    u = zVecBufNC(prob.param[k].knot);
    for( i=param[k].order+1; i<=zBSplineParamCPNum(&param[k]); i++ )
      if( u[i] < u[i-1] || u[i] <= u[i-param[k].order] ) result = false;
    if( !zVecEqual( prob.param[k].knot, param[k].knot, zTOL ) ) continue;
    result = false; /* knots have to be moved */
  }
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param[0] );
  zBSplineParamFree( &param[1] );
  zAssert( zNURBSFitterSolve (surface, ridges), result );
}

void assert_nurbs_fitter(void)
{
  zNURBSFitter prob;
  zBSplineParam param;
  int i;
  bool result = true;

  zBSplineParamAlloc( &param, 3, 6, 0 );
  zBSplineParamKnotInit( &param );
  zEchoOff();
  if( zNURBSFitterAlloc( &prob, &param, NULL, 0, 10 ) || zNURBSFitterAlloc( &prob, &param, NULL, 2, 0 ) ) result = false;
  zNURBSFitterFree( &prob );
  if( zNURBSFitterAlloc( &prob, &param, NULL, 2, 10 ) != &prob || prob.param_num != 1 || prob.cp_num != 6 ) result = false;
  for( i=0; i<prob.cp_num; i++ )
    if( prob.weight[i] != 1 || prob.cp_is_fixed[i] ) result = false;
  for( i=0; i<prob.point_num; i++ ){
    *zNURBSFitterParam(&prob,i) = zBSplineParamKnotE(&param) * i / 9;
    zNURBSFitterPoint(&prob,i)[0] = i;
  }
  if( zNURBSFitterEval( &prob ) != 285 ) result = false; /* control points are at the origin */
  if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != 0 || zNURBSFitterEval( &prob ) > zTOL ) result = false;
  *zNURBSFitterParam(&prob,5) = -1; /* out of range */
  if( zNURBSFitterEval( &prob ) != HUGE_VAL || zNURBSFitterSolve( &prob, 0, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  zNURBSFitterFree( &prob );
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param );
  zAssert( zNURBSFitter (alloc, eval, free), result );
}

void assert_bspline_basis_knot_diff(void)
{
  zBSplineParam param;
  double diff[60], basis1[6], basis2[6], t, org;
  int order, i, j, k, l, seg;
  const int num = 20;
  const double h = 1.0e-6;
  bool result = true;

  for( order=1; order<=5; order++ ){
    bspline_param_rand( &param, order, order + 6 );
    for( k=0; k<num; k++ ){ /* not at the knots */
      t = zBSplineParamKnotS(&param) + ( zBSplineParamKnotE(&param) - zBSplineParamKnotS(&param) ) * ( k + zRandF(0.1,0.9) ) / num;
      seg = zBSplineParamBasisKnotDiff( &param, t, diff );
      if( seg != zBSplineParamSeg( &param, t ) ) result = false;
      if( t - zBSplineParamKnot(&param,seg) < 1.0e-3 || zBSplineParamKnot(&param,seg+1) - t < 1.0e-3 ) continue;
      for( i=0; i<2*order; i++ ){
        l = seg - order + 1 + i;
        if( l <= order || l >= zBSplineParamCPNum(&param) ){
          for( j=0; j<=order; j++ )
            if( diff[i*(order+1)+j] != 0 ) result = false;
          continue;
        }
        if( zBSplineParamKnot(&param,l) - zBSplineParamKnot(&param,l-1) < 2*h ||
            zBSplineParamKnot(&param,l+1) - zBSplineParamKnot(&param,l) < 2*h ) continue; /* multiplexed */
        org = zBSplineParamKnot(&param,l);
        zBSplineParamSetKnot( &param, l, org + h ); zBSplineParamBasisAll( &param, t, basis1, NULL );
        zBSplineParamSetKnot( &param, l, org - h ); zBSplineParamBasisAll( &param, t, basis2, NULL );
        zBSplineParamSetKnot( &param, l, org );
        for( j=0; j<=order; j++ )
          if( !zEqual( diff[i*(order+1)+j], ( basis1[j] - basis2[j] ) / ( 2 * h ), 1.0e-7 ) ) result = false;
      }
    }
    zBSplineParamFree( &param );
  }
  zAssert( zBSplineParamBasisKnotDiff, result );
}

/* set random points on a NURBS defined by a fitter to another */
static void _nurbs_fitter_points(const zNURBSFitter *org, zNURBSFitter *prob)
{
  int i, j, k, l, s[2], n1, p0, p1;
  double b[2][5], den, w;

  p0 = org->param[0].order;
  p1 = org->param_num == 1 ? 0 : org->param[1].order;
  n1 = org->param_num == 1 ? 1 : zBSplineParamCPNum(&org->param[1]);
  b[1][0] = 1;
  s[1] = 0;
  for( k=0; k<org->point_num; k++ ){
    for( i=0; i<org->param_num; i++ )
      s[i] = zBSplineParamBasisAll( &org->param[i], zNURBSFitterParam(org,k)[i], b[i], NULL );
    zRawVecZero( zNURBSFitterPoint(prob,k), org->dim );
    for( den=0, i=0; i<=p0; i++ )
      for( j=0; j<=p1; j++ ){
        l = ( s[0] - p0 + i ) * n1 + s[1] - p1 + j;
        den += ( w = org->weight[l] * b[0][i] * b[1][j] );
        zRawVecCatDRC( zNURBSFitterPoint(prob,k), w, zNURBSFitterCP(org,l), org->dim );
      }
    zRawVecDivDRC( zNURBSFitterPoint(prob,k), den, org->dim );
  }
}

/* prepare a pair of fitters of a closed curve or a closed surface. wrap[i] is the number of control points to
 * coincide along the i-th axis, and the knots are periodic if it is equal to the order. */
static void _nurbs_fitter_closed(const int order[2], const int num[2], const int wrap[2], int point_num, zNURBSFitter *org, zNURBSFitter *prob)
{
  zBSplineParam param[2];
  int i, j, i0, j0, k, dim, n1;

  dim = num[1] > 1 ? 3 : 2;
  n1 = num[1];
  for( i=0; i<2; i++ ){
    zBSplineParamAlloc( &param[i], order[i], num[i], 0 );
    zBSplineParamKnotInit( &param[i] );
    if( wrap[i] > 1 )
      for( j=0; j<zBSplineParamKnotNum(&param[i]); j++ ) zBSplineParamKnot(&param[i],j) = j - order[i];
  }
  zNURBSFitterAlloc( org, &param[0], n1 > 1 ? &param[1] : NULL, dim, point_num );
  zNURBSFitterAlloc( prob, &param[0], n1 > 1 ? &param[1] : NULL, dim, point_num );
  for( k=0, i=0; i<num[0]; i++ )
    for( j=0; j<num[1]; j++, k++ ){
      i0 = i >= num[0] - wrap[0] ? i - num[0] + wrap[0] : i;
      j0 = j >= num[1] - wrap[1] ? j - num[1] + wrap[1] : j;
      if( ( prob->cp_same[k] = i0 * n1 + j0 ) == k ){
        org->weight[k] = zRandF(1,2);
        org->cp[k*dim  ] = 5 * cos(zPIx2*i/(num[0]-wrap[0])) + zRandF(-0.3,0.3);
        org->cp[k*dim+1] = 5 * sin(zPIx2*i/(num[0]-wrap[0])) + zRandF(-0.3,0.3);
        if( dim == 3 ) org->cp[k*dim+2] = ( wrap[1] > 0 ? 3 * sin(zPIx2*j/(n1-wrap[1])) : j ) + zRandF(-0.3,0.3);
        if( wrap[1] > 0 ) zRawVecMulDRC( &org->cp[k*dim], 1 + 0.4 * cos(zPIx2*j/(n1-wrap[1])), 2 );
      } else{
        org->weight[k] = org->weight[prob->cp_same[k]];
        zRawVecCopy( zNURBSFitterCP(org,prob->cp_same[k]), zNURBSFitterCP(org,k), dim );
      }
    }
  for( k=0; k<point_num; k++ )
    for( i=0; i<org->param_num; i++ )
      zNURBSFitterParam(org,k)[i] = zRandF( zBSplineParamKnotS(&param[i])+0.02, zBSplineParamKnotE(&param[i])-0.02 );
  memcpy( prob->t, org->t, sizeof(double)*point_num*org->param_num );
  _nurbs_fitter_points( org, prob );
  zBSplineParamFree( &param[0] );
  zBSplineParamFree( &param[1] );
}

/* check if the control points and the weights to coincide are exactly the same */
static bool _nurbs_fitter_is_same(const zNURBSFitter *fitter)
{
  int i;

  for( i=0; i<fitter->cp_num; i++ )
    if( fitter->weight[i] != fitter->weight[fitter->cp_same[i]] ||
        memcmp( zNURBSFitterCP(fitter,i), zNURBSFitterCP(fitter,fitter->cp_same[i]), sizeof(double)*fitter->dim ) != 0 ) return false;
  return true;
}

/* fitting of closed curves and surfaces */
void assert_nurbs_fit_closed(void)
{
  static const int order[] = { 3, 2 };
  static const int num[][2] = { { 9, 1 }, { 8, 6 }, { 8, 6 }, { 8, 6 } };
  static const int closed[][2] = { { 1, 0 }, { 1, 0 }, { 0, 1 }, { 1, 1 } };
  zNURBSFitter org, prob;
  int i, j, k, flag, periodic, ord[2], wrap[2], point_num, ret;
  double e;
  bool result = true;

  for( k=0; k<4; k++ )
    for( periodic=0; periodic<2; periodic++ )
      for( flag=0; flag<8; flag++ ){
        if( periodic && ( flag & ZM_NURBS_FIT_KNOT ) ) continue;
        for( i=0; i<2; i++ ){
          ord[i] = num[k][i] == 1 ? 0 : order[i];
          wrap[i] = closed[k][i] ? ( periodic ? order[i] : 1 ) : 0;
        }
        point_num = k == 0 ? 60 : 250;
        _nurbs_fitter_closed( ord, num[k], wrap, point_num, &org, &prob );
        for( i=0; i<prob.cp_num; i++ )
          prob.weight[i] = org.weight[i] * ( flag & ZM_NURBS_FIT_WEIGHT ? zRandF(0.95,1.05) : 1 );
        if( flag & ZM_NURBS_FIT_PARAM )
          for( i=0; i<point_num*prob.param_num; i++ ) prob.t[i] += zRandF(-0.01,0.01);
        if( flag & ZM_NURBS_FIT_KNOT )
          for( j=0; j<prob.param_num; j++ )
            for( i=ord[j]+1; i<num[k][j]; i++ ) zBSplineParamKnot(&prob.param[j],i) += zRandF(-0.05,0.05);
        ret = zNURBSFitterSolve( &prob, flag, 1.0e-6, 200 );
        e = ret < 0 ? HUGE_VAL : zNURBSFitterEval( &prob );
        if( !( e < 1.0e-6 ) || !_nurbs_fitter_is_same( &prob ) ){
          eprintf( "closed: case = %d, periodic = %d, flag = %d: count = %d, error = %g\n", k, periodic, flag, ret, e );
          result = false;
        }
        zNURBSFitterFree( &org );
        zNURBSFitterFree( &prob );
      }
  zAssert( zNURBSFitterSolve (closed curves and surfaces), result );
}

/* fitting to noisy points with control points which coincide in an arbitrary way, where some control points
 * and weights are fixed. The error must not be decreased by any small change of the variables. */
void assert_nurbs_fit_same(void)
{
  static const int order[] = { 3, 2 }, num[] = { 7, 6 }, wrap[] = { 0, 0 };
  zNURBSFitter org, prob;
  int i, j, k, l, flag, ret;
  double e, d, cp[3], w[2];
  bool result = true;

  for( flag=0; flag<2; flag++ ){ /* without and with ZM_NURBS_FIT_WEIGHT */
    _nurbs_fitter_closed( order, num, wrap, 400, &org, &prob );
    for( i=0; i<1200; i++ ) prob.point[i] += zRandF(-0.02,0.02);
    memcpy( prob.weight, org.weight, sizeof(double)*42 );
    for( i=1; i<6; i++ ) prob.cp_same[i] = i - 1; /* a pole */
    prob.cp_same[41] = 36;
    prob.cp_same[20] = 14;
    zRawVecCopy( zNURBSFitterCP(&org,25), zNURBSFitterCP(&prob,25), 3 );
    zRawVecCopy( zNURBSFitterCP(&org,25), cp, 3 );
    prob.cp_is_fixed[25] = true;
    prob.weight_is_fixed[14] = prob.weight_is_fixed[30] = true;
    w[0] = prob.weight[14];
    w[1] = prob.weight[30];
    ret = zNURBSFitterSolve( &prob, flag, 1.0e-12, 300 );
    e = zNURBSFitterEval( &prob );
    if( ret < 0 || !_nurbs_fitter_is_same( &prob ) || memcmp( cp, zNURBSFitterCP(&prob,25), sizeof(double)*3 ) != 0 ||
        prob.weight[14] != w[0] || prob.weight[20] != w[0] || prob.weight[30] != w[1] ){
      eprintf( "constraints are not satisfied: flag = %d, count = %d\n", flag, ret );
      result = false;
    }
    for( i=0; i<42; i++ )
      for( j=0; j<(flag?4:3); j++ )
        for( d=-1.0e-3; d<2.0e-3; d+=2.0e-3 ){
          if( prob.cp_same[i] != i || ( j < 3 ? prob.cp_is_fixed[i] : prob.weight_is_fixed[i] ) ) continue;
          for( k=i; k<42; k++ ){
            for( l=k; prob.cp_same[l]!=l; l=prob.cp_same[l] );
            if( l != i ) continue;
            if( j < 3 ) zNURBSFitterCP(&prob,k)[j] += d; else prob.weight[k] *= 1 + d;
          }
          if( zNURBSFitterEval( &prob ) < e * ( 1 - 1.0e-6 ) ){
            eprintf( "not optimal: flag = %d, control point #%d, component %d\n", flag, i, j );
            result = false;
          }
          for( k=i; k<42; k++ ){
            for( l=k; prob.cp_same[l]!=l; l=prob.cp_same[l] );
            if( l != i ) continue;
            if( j < 3 ) zNURBSFitterCP(&prob,k)[j] -= d; else prob.weight[k] /= 1 + d;
          }
        }
    zNURBSFitterFree( &org );
    zNURBSFitterFree( &prob );
  }
  zAssert( zNURBSFitterSolve (coincident control points and fixed weights), result );
}

/* invalid control points to coincide with are rejected */
void assert_nurbs_fit_same_invalid(void)
{
  static const int order[] = { 3, 2 }, num[] = { 6, 5 }, wrap[] = { 0, 0 };
  zNURBSFitter org, prob;
  bool result = true;

  _nurbs_fitter_closed( order, num, wrap, 200, &org, &prob );
  zEchoOff();
  prob.cp_same[3] = 4;
  if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != -1 ) result = false;
  prob.cp_same[3] = -1;
  if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  prob.cp_same[3] = 0;
  if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != 0 ) result = false;
  zNURBSFitterFree( &org );
  zNURBSFitterFree( &prob );
  zAssert( zNURBSFitterSolve (invalid control points to coincide with), result );
}

/* fitting of a curve to points only at the both ends, where coincident control points are adjacent */
void assert_nurbs_fit_same_lack(void)
{
  zNURBSFitter prob;
  zBSplineParam param;
  int i;
  bool result;

  zBSplineParamAlloc( &param, 1, 8, 0 );
  zBSplineParamKnotInit( &param );
  zNURBSFitterAlloc( &prob, &param, NULL, 1, 2 );
  prob.t[1] = zBSplineParamKnotE(&param);
  prob.point[0] = prob.point[1] = 5;
  prob.cp_same[4] = 3;
  result = zNURBSFitterSolve( &prob, 0, 0, 0 ) == 0;
  for( i=0; i<8; i++ )
    if( !zEqual( prob.cp[i], 5, 1.0e-6 ) ) result = false;
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param );
  zAssert( zNURBSFitterSolve (coincident control points, lack of points), result );
}

/* piecewise constant curve with intervals without any points, which are linearly interpolated */
void assert_nurbs_fit_order0(void)
{
  zNURBSFitter prob;
  zBSplineParam param;
  int i;
  bool result;

  zBSplineParamAlloc( &param, 0, 6, 0 );
  zBSplineParamKnotInit( &param );
  zNURBSFitterAlloc( &prob, &param, NULL, 1, 2 );
  prob.t[0] = 0.5;
  prob.t[1] = 4.5;
  prob.point[0] = 1;
  prob.point[1] = 5;
  result = zNURBSFitterSolve( &prob, 0, 0, 0 ) == 0;
  for( i=0; i<6; i++ )
    if( !zEqual( prob.cp[i], zMin( i + 1, 5 ), 1.0e-6 ) ) result = false;
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param );
  zAssert( zNURBSFitterSolve (order 0, lack of points), result );
}

/* sum of the squared distances and the regularization term of a fitter */
static double _nurbs_fitter_cost(zNURBSFitter *fitter)
{
  int axis, i, j, k, l, p, n, c[3], var_num = 0;
  double g[3], w, d, *u, sum = 0;
  const zBSplineParam *param;

  for( i=0; i<fitter->cp_num; i++ )
    if( fitter->cp_same[i] == i ) var_num++;
  for( axis=0; axis<fitter->param_num; axis++ ){
    param = &fitter->param[axis];
    p = param->order;
    n = zBSplineParamCPNum(param);
    u = zVecBufNC(param->knot);
    for( i=1; i<n-1; i++ ){
      for( k=0; k<3; k++ )
        for( g[k]=0, l=1; l<=p; l++ ) g[k] += u[i-1+k+l] / p;
      w = p < 2 ? 1 : zMin( ( u[i+p] - u[i+1] ) / ( ( p - 1 ) * ( u[n] - u[p] ) / ( n - p ) ), 1 );
      for( j=0; j<fitter->cp_num/n; j++ ){
        for( k=0; k<3; k++ ) c[k] = axis == 0 ? ( i - 1 + k ) * ( fitter->cp_num / n ) + j : j * n + i - 1 + k;
        if( fitter->cp_same[c[0]] != c[0] && fitter->cp_same[c[1]] != c[1] && fitter->cp_same[c[2]] != c[2] ) continue;
        for( l=0; l<fitter->dim; l++ ){
          d = p == 0 ? 0.5 : ( g[1] - g[0] ) / ( g[2] - g[0] );
          d = ( 1 - d ) * zNURBSFitterCP(fitter,c[0])[l] + d * zNURBSFitterCP(fitter,c[2])[l] - zNURBSFitterCP(fitter,c[1])[l];
          sum += w * zSqr( 2 * d );
        }
      }
    }
  }
  return zNURBSFitterEval( fitter ) + fitter->reg_coeff * fitter->point_num / var_num * sum;
}

/* fitting with regularization. The function to be minimized must not be decreased by any small change of the
 * control points, if they are the only variables. */
void assert_nurbs_fit_reg(void)
{
  static const int order[][2] = { { 3, 0 }, { 1, 0 }, { 0, 0 }, { 3, 0 }, { 3, 2 }, { 3, 2 }, { 1, 3 }, { 0, 1 } };
  static const int num[][2] = { { 9, 1 }, { 9, 1 }, { 9, 1 }, { 10, 1 }, { 8, 6 }, { 8, 7 }, { 7, 6 }, { 6, 7 } };
  static const int wrap[][2] = { { 0, 0 }, { 0, 0 }, { 0, 0 }, { 3, 0 }, { 1, 0 }, { 3, 2 }, { 0, 1 }, { 0, 0 } };
  zNURBSFitter org, prob;
  int i, j, k, l, flag, ret;
  double e, d;
  bool result = true;

  for( k=0; k<8; k++ )
    for( flag=0; flag<8; flag++ ){
      if( flag != 0 && flag != ZM_NURBS_FIT_WEIGHT && ( flag != ZM_NURBS_FIT_KNOT || wrap[k][0] > 1 ) ) continue;
      _nurbs_fitter_closed( order[k], num[k], wrap[k], num[k][1] == 1 ? 30 : 150, &org, &prob );
      for( i=0; i<prob.point_num*prob.dim; i++ ) prob.point[i] += flag == 0 ? zRandF(-0.1,0.1) : zRandF(-0.02,0.02);
      prob.reg_coeff = 0.01;
      ret = zNURBSFitterSolve( &prob, flag, 1.0e-12, 300 );
      e = _nurbs_fitter_cost( &prob );
      if( ret < 0 || !_nurbs_fitter_is_same( &prob ) ) result = false;
      if( flag != 0 ){ /* the control points are almost optimal for the other variables obtained. */
        if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != 0 || _nurbs_fitter_cost( &prob ) < 0.9 * e ){
          eprintf( "regularization: case %d, flag = %d, count = %d: %g > %g\n", k, flag, ret, e, _nurbs_fitter_cost( &prob ) );
          result = false;
        }
      } else
      for( i=0; i<prob.cp_num; i++ )
        for( j=0; j<prob.dim; j++ )
          for( d=-1.0e-2; d<2.0e-2; d+=2.0e-2 ){
            if( prob.cp_same[i] != i ) continue;
            for( l=i; l<prob.cp_num; l++ )
              if( prob.cp_same[l] == i ) zNURBSFitterCP(&prob,l)[j] += d;
            if( _nurbs_fitter_cost( &prob ) < e * ( 1 - 1.0e-6 ) ){
              eprintf( "regularization: case %d, flag = %d, count = %d: not optimal at #%d\n", k, flag, ret, i );
              result = false;
            }
            for( l=i; l<prob.cp_num; l++ )
              if( prob.cp_same[l] == i ) zNURBSFitterCP(&prob,l)[j] -= d;
          }
      zNURBSFitterFree( &org );
      zNURBSFitterFree( &prob );
    }
  zAssert( zNURBSFitterSolve (regularization), result );
}

/* regularization has no effect on a polyline with the constant speed of which the corners are at the knots
 * multiplexed up to the order, even if the other knots are nonuniform */
void assert_nurbs_fit_reg_corner(void)
{
  static const double knot[] = { 0, 0, 0, 0, 0.3, 1, 1, 1, 1.2, 1.9, 2, 2, 2, 2.6, 3, 3, 3, 3 };
  zNURBSFitter prob;
  zBSplineParam param;
  int i, ret;
  double t, e;
  bool result = true;
  const int num = 200;

  zBSplineParamAlloc( &param, 3, 14, 0 );
  memcpy( zVecBufNC(param.knot), knot, sizeof(knot) );
  zNURBSFitterAlloc( &prob, &param, NULL, 2, num );
  for( i=0; i<num; i++ ){
    prob.t[i] = t = 3.0 * i / ( num - 1 );
    prob.point[i*2  ] = zLimit( t, 0, 1 ) - zLimit( t - 2, 0, 1 );
    prob.point[i*2+1] = zLimit( t - 1, 0, 1 );
  }
  prob.reg_coeff = 1;
  ret = zNURBSFitterSolve( &prob, 0, 0, 0 );
  if( ret != 0 || !( ( e = zNURBSFitterEval( &prob ) ) < 1.0e-12 ) ){
    eprintf( "count = %d, error = %g\n", ret, ret < 0 ? 0 : e );
    result = false;
  }
  /* the corners are formed by optimization of the knots regardless of regularization */
  for( i=4; i<14; i++ ) zBSplineParamKnot(&prob.param[0],i) = 3.0 * ( i - 3 ) / 11;
  prob.reg_coeff = 0.01;
  ret = zNURBSFitterSolve( &prob, ZM_NURBS_FIT_KNOT, 1.0e-6, 200 );
  if( ret < 0 || !( ( e = zNURBSFitterEval( &prob ) ) < 1.0e-8 ) ){
    eprintf( "optimization of knots: count = %d, error = %g\n", ret, ret < 0 ? 0 : e );
    result = false;
  }
  zEchoOff();
  prob.reg_coeff = -1.0e-9;
  if( zNURBSFitterSolve( &prob, 0, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  zNURBSFitterFree( &prob );
  zBSplineParamFree( &param );
  zAssert( zNURBSFitterSolve (regularization, corners), result );
}

/* control points around a region without any points do not go away due to regularization */
void assert_nurbs_fit_reg_gap(void)
{
  static const int order[] = { 3, 3 }, num[] = { 12, 9 }, wrap[] = { 1, 0 };
  zNURBSFitter org, prob;
  int i, k, flag;
  double t[2];
  bool result = true;

  for( flag=0; flag<8; flag++ ){
    _nurbs_fitter_closed( order, num, wrap, 400, &org, &prob );
    for( i=0; i<org.cp_num; i++ ) org.weight[i] = 1;
    for( k=0; k<org.point_num; k++ ){
      do{
        for( i=0; i<2; i++ )
          t[i] = zRandF( zBSplineParamKnotS(&org.param[i]), zBSplineParamKnotE(&org.param[i]) );
      } while( fabs( t[0] - 5 ) < 1.5 && fabs( t[1] - 3 ) < 1.5 );
      memcpy( zNURBSFitterParam(&org,k), t, sizeof(t) );
      memcpy( zNURBSFitterParam(&prob,k), t, sizeof(t) );
    }
    _nurbs_fitter_points( &org, &prob );
    for( i=0; i<prob.point_num*3; i++ ) prob.point[i] += zRandF(-0.05,0.05);
    prob.reg_coeff = 1.0e-3;
    if( zNURBSFitterSolve( &prob, flag, 0, 50 ) < 0 ) result = false;
    for( i=0; i<prob.cp_num; i++ )
      if( zRawVecNorm( zNURBSFitterCP(&prob,i), 3 ) > 20 ){
        eprintf( "flag = %d: control point #%d is at the distance of %g\n", flag, i, zRawVecNorm( zNURBSFitterCP(&prob,i), 3 ) );
        result = false;
      }
    zNURBSFitterFree( &org );
    zNURBSFitterFree( &prob );
  }
  zAssert( zNURBSFitterSolve (regularization, region without points), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_nurbs_alloc();
  assert_nurbs_clone();
  assert_bspline_basis_all();
  assert_bspline_basis_knot_diff();
  assert_nurbs_insert_knot();
  assert_nurbs_delete_knot();
  assert_nurbs_insert_delete_knot_invalid();
  assert_bspline_insert_delete_knot_surface();
  assert_nurbs_fit_recover();
  assert_nurbs_fit_optimality();
  assert_nurbs_fit_helix();
  assert_nurbs_fit_fix_end();
  assert_nurbs_fit_corner();
  assert_nurbs_fit_jump();
  assert_nurbs_fit_lack();
  assert_nurbs_fit_invalid();
  assert_nurbs_fitter();
  assert_nurbs_fit_surface();
  assert_nurbs_fit_surface_ridge();
  assert_nurbs_fit_surface_lack();
  assert_nurbs_fit_closed();
  assert_nurbs_fit_same();
  assert_nurbs_fit_same_invalid();
  assert_nurbs_fit_same_lack();
  assert_nurbs_fit_order0();
  assert_nurbs_fit_reg();
  assert_nurbs_fit_reg_corner();
  assert_nurbs_fit_reg_gap();
  return 0;
}
