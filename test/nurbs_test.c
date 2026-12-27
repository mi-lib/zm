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

int main(int argc, char *argv[])
{
  zRandInit();
  assert_nurbs_alloc();
  assert_nurbs_clone();
  assert_bspline_basis_all();
  assert_bspline_basis_knot_diff();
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
  return 0;
}
