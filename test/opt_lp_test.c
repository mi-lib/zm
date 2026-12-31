#include <zm/zm_opt.h>

bool generate_lp(int n, int m, zVec *c, zMat *a, zVec *b, zVec *ans)
{
  zVec ans_dual, l;
  zIndex index;
  bool ret = false;
  int i;

  if( m >= n ){
    eprintf( "cannot generate a solvable problem with the number of equalities %d > the number of variables %d\n", m, n );
    return false;
  }
  *c = zVecAlloc( n );
  *a = zMatAlloc( m, n );
  *b = zVecAlloc( m );
  *ans = zVecAlloc( n );
  ans_dual = zVecAlloc( n );
  l = zVecAlloc( m );
  index = zIndexCreate( n );
  if( !*c || !*a || !*b || !*ans || !ans_dual || !l || !index )
    goto TERMINATE;

  zIndexShuffle( index );
  for( i=0; i<m; i++ ){
    zVecSetElemNC( *ans, zIndexElemNC(index,i), zRandF( 0, 10 ) );
    zVecSetElemNC( ans_dual, zIndexElemNC(index,i), 0 );
  }
  for( ; i<n; i++ ){
    zVecSetElemNC( *ans, zIndexElemNC(index,i), 0 );
    zVecSetElemNC( ans_dual, zIndexElemNC(index,i), zRandF( 0, 10 ) );
  }
  zMatRandUniform( *a, -10, 10 ); /* NOTE: this does not strictly guarantee that a is row-fullrank. */
  zMulMatVec( *a, *ans, *b );
  zVecRandUniform( l, -5, 5 ); /* lambda vector */
  zMulMatTVec( *a, l, *c );
  zVecAddDRC( *c, ans_dual );
  ret = true;

 TERMINATE:
  zVecFreeAtOnce( 2, ans_dual, l );
  zIndexFree( index );
  if( !ret ){
    zVecFree( *c );
    zMatFree( *a );
    zVecFree( *b );
    zVecFree( *ans );
  }
  return ret;
}

int check_answer(zVec x, zVec ans, double tol, bool *result)
{
  if( !zVecEqual( x, ans, tol ) ){
    *result = false;
    eprintf( ">> failure case detected <<\n" );
    zVecFPrint( stderr, ans );
    zVecFPrint( stderr, x );
    return 0;
  }
  return 1;
}

void assert_lp_simplex(void)
{
  zMat a;
  zVec c, b, ans, x;
  double cost;
  const int n = 10, m = 6;
  const double tol = 1.0e-8;
  int num_trial = 100;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_lp( n, m, &c, &a, &b, &ans ) ) return;
    x = zVecAlloc( n );
    zLPSolveSimplex( a, b, c, x, &cost );
    check_answer( x, ans, tol, &result );
    zMatFree( a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zLPSolveSimplex (regular case), result );
}

/* generate a problem with redundant equality constraints from a regular problem with m independent
 * equality constraints, where nr redundant constraints, which are linear combinations of the independent
 * ones, are inserted at random positions, and the constraints are scaled by s. */
bool generate_lp_redundant(int n, int m, int nr, double s, zVec *c, zMat *a, zVec *b, zVec *ans)
{
  zMat a0;
  zVec b0;
  zIndex index;
  int i, j, k, p, q;
  double cp, cq;

  if( !generate_lp( n, m, c, &a0, &b0, ans ) ) return false;
  *a = zMatAlloc( m+nr, n );
  *b = zVecAlloc( m+nr );
  index = zIndexCreate( m+nr );
  if( !*a || !*b || !index ){
    zMatFree( *a );
    zVecFreeAtOnce( 3, *b, *c, *ans );
    zMatFree( a0 );
    zVecFree( b0 );
    zIndexFree( index );
    return false;
  }
  zIndexShuffle( index );
  for( i=0; i<m; i++ )
    for( j=0; j<n; j++ )
      zMatSetElemNC( *a, zIndexElemNC(index,i), j, zMatElemNC(a0,i,j) );
  for( ; i<m+nr; i++ ){
    p = zRandI( 0, m-1 );
    q = zRandI( 0, m-1 );
    cp = zRandF( -2, 2 );
    cq = zRandI( 0, 1 ) ? zRandF( -2, 2 ) : 0;
    k = zIndexElemNC(index,i);
    for( j=0; j<n; j++ )
      zMatSetElemNC( *a, k, j, cp*zMatElemNC(a0,p,j) + cq*zMatElemNC(a0,q,j) );
  }
  zMatMulDRC( *a, s );
  zMulMatVec( *a, *ans, *b );
  zMatFree( a0 );
  zVecFree( b0 );
  zIndexFree( index );
  return true;
}

/* check if x satisfies a x = b and x >= 0. */
bool check_lp_feasible(zMat a, zVec b, zVec x, double tol)
{
  zVec r;
  bool ret;

  if( !( r = zVecAlloc( zVecSizeNC(b) ) ) ) return false;
  zMulMatVec( a, x, r );
  zVecSubDRC( r, b );
  ret = zVecNorm( r ) <= tol * ( 1 + zVecNorm( b ) ) && zVecElemMin( x, NULL ) >= -tol * ( 1 + zVecElemAbsMax( x, NULL ) );
  zVecFree( r );
  return ret;
}

void assert_lp_simplex_redundant(void)
{
  zMat a;
  zVec c, b, ans, x;
  double cost, s;
  const int n = 10, m = 5;
  const double tol = 1.0e-8;
  int num_trial = 100;
  bool result_solve = true, result_feasible = true;

  for( ; num_trial>0; num_trial-- ){
    s = pow( 10, zRandF( -6, 6 ) );
    if( !generate_lp_redundant( n, m, zRandI( 1, 3 ), s, &c, &a, &b, &ans ) ) return;
    if( !( x = zVecAlloc( n ) ) ) break;
    if( !zLPSolveSimplex( a, b, c, x, &cost ) ){
      eprintf( ">> failure case detected (scale = %g) <<\n", s );
      result_solve = false;
    } else
      check_answer( x, ans, tol, &result_solve );
    if( !zLPFeasibleBase( a, b, x ) || !check_lp_feasible( a, b, x, tol ) ){
      eprintf( ">> infeasible base detected (scale = %g) <<\n", s );
      result_feasible = false;
    }
    zMatFree( a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zLPSolveSimplex (redundant equality constraints), result_solve );
  zAssert( zLPFeasibleBase (redundant equality constraints), result_feasible );
}

/* constraints with a variety of scales of coefficients. */
void assert_lp_simplex_scaled(void)
{
  zMat a;
  zVec c, b, ans, x;
  double cost, s;
  const int n = 20, m = 8;
  const double tol = 1.0e-8;
  int i, num_trial = 100;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_lp( n, m, &c, &a, &b, &ans ) ) return;
    if( !( x = zVecAlloc( n ) ) ) break;
    for( i=0; i<m; i++ ){
      s = pow( 10, zRandF( -6, 6 ) );
      zRawVecMulDRC( zMatRowBufNC(a,i), s, n );
      zVecElemNC(b,i) *= s;
    }
    if( !zLPSolveSimplex( a, b, c, x, &cost ) )
      result = false;
    else
      check_answer( x, ans, tol, &result );
    zMatFree( a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zLPSolveSimplex (variously scaled constraints), result );
}

/* find a feasible base for inequality constraints on free variables, which include pairs of nearly
 * parallel constraints. If gap is positive, one of the pairs is contradictory. */
bool check_lp_feasible_base_parallel(double diff, double gap, int num_trial)
{
  zMat a;
  zVec b, x, p;
  double v;
  const int n = 8, m = 20, np = 4;
  const double tol = 1.0e-8;
  int i, j;
  bool ret, result = true;

  /* a (x+ - x-) - s = b, where x+, x- and s are non-negative */
  a = zMatAlloc( m, 2*n+m );
  b = zVecAlloc( m );
  x = zVecAlloc( 2*n+m );
  p = zVecAlloc( n ); /* a feasible point */
  if( !a || !b || !x || !p ){
    result = false;
    goto TERMINATE;
  }
  for( ; num_trial>0; num_trial-- ){
    zVecRandUniform( p, -10, 10 );
    for( i=0; i<m; i++ ){
      for( v=0, j=0; j<n; j++ ){
        zMatSetElemNC( a, i, j, i >= np && i < 2*np ? -zMatElemNC(a,i-np,j) + zRandF(-diff,diff) : zRandF(-1,1) );
        zMatSetElemNC( a, i, n+j, -zMatElemNC(a,i,j) );
        v += zMatElemNC(a,i,j) * zVecElemNC(p,j);
      }
      zMatSetElemNC( a, i, 2*n+i, -1 );
      zVecSetElemNC( b, i, i < 2*np ? v : v - zRandF(0.1,5) );
    }
    if( gap > 0 ){
      for( j=0; j<n; j++ ){
        zMatSetElemNC( a, np, j, -zMatElemNC(a,0,j) );
        zMatSetElemNC( a, np, n+j, -zMatElemNC(a,0,n+j) );
      }
      zVecSetElemNC( b, np, -zVecElemNC(b,0) + gap );
      zEchoOff();
    }
    ret = zLPFeasibleBase( a, b, x );
    zEchoOn();
    if( gap > 0 ? ret : !ret || !check_lp_feasible( a, b, x, tol ) ) result = false;
  }
 TERMINATE:
  zMatFree( a );
  zVecFreeAtOnce( 3, b, x, p );
  return result;
}

void assert_lp_feasible_base_parallel(void)
{
  zAssert( zLPFeasibleBase (nearly parallel constraints),
    check_lp_feasible_base_parallel( 1.0e-7, 0, 500 ) && check_lp_feasible_base_parallel( 1.0e-9, 0, 500 ) );
  zAssert( zLPFeasibleBase (contradictory constraints),
    check_lp_feasible_base_parallel( 1.0e-9, 1, 500 ) && check_lp_feasible_base_parallel( 1.0e-9, 1.0e-6, 500 ) );
}

/* contradictory problems that had been misjudged as feasible, which are reproduced from the seeds. */
void assert_lp_feasible_base_contradictory(void)
{
  const uint32_t seed[] = { 13390, 16585, 16715, 18516, 31759, 32092, 36418, 38062, 43094, 43776 };
  const int num = sizeof(seed) / sizeof(uint32_t);
  int i;
  bool result = true;

  for( i=0; i<num; i++ ){
    zRandInitSeed( seed[i] );
    if( !check_lp_feasible_base_parallel( 1.0e-11, 1.0e-3, 1 ) ) result = false;
  }
  zRandInit();
  zAssert( zLPFeasibleBase (contradictory constraints with small pivots), result );
}

/* solutions with largely negative variables must not be returned even if small pivots spoil the tableau. */
void assert_lp_simplex_parallel(void)
{
  zMat a;
  zVec b, c, x, p;
  double v, x_max;
  const int n = 8, m = 20, np = 4;
  const double diff = 1.0e-11;
  const double tol = 1.0e-2;
  int i, j, k;
  const int num = 500;
  bool result = true;

  a = zMatAlloc( m, 2*n+m );
  b = zVecAlloc( m );
  c = zVecAlloc( 2*n+m );
  x = zVecAlloc( 2*n+m );
  p = zVecAlloc( n ); /* a feasible point */
  for( j=0; j<m; j++ ) zVecSetElemNC( c, 2*n+j, 1 );
  zEchoOff();
  for( k=0; k<num; k++ ){
    zVecRandUniform( p, -10, 10 );
    for( i=0; i<m; i++ ){
      for( v=0, j=0; j<n; j++ ){
        zMatSetElemNC( a, i, j, i >= np && i < 2*np ? -zMatElemNC(a,i-np,j) + zRandF(-diff,diff) : zRandF(-1,1) );
        zMatSetElemNC( a, i, n+j, -zMatElemNC(a,i,j) );
        v += zMatElemNC(a,i,j) * zVecElemNC(p,j);
      }
      zMatSetElemNC( a, i, 2*n+i, -1 );
      zVecSetElemNC( b, i, i < 2*np ? v : v - zRandF(0.1,5) );
    }
    if( !zLPSolveSimplex( a, b, c, x, NULL ) ) continue; /* might be trapped */
    x_max = zMax( 1, zVecElemAbsMax( x, NULL ) );
    if( zVecElemMin( x, NULL ) < -tol * x_max ) result = false;
  }
  zEchoOn();
  zMatFree( a );
  zVecFreeAtOnce( 4, b, c, x, p );
  zAssert( zLPSolveSimplex (nearly parallel constraints), result );
}

/* Beale's example, which cycles by Dantzig's rule with the first-found leaving variable. */
/* free variables represented as x+ - x- under nearly parallel constraints, where the reduced cost of x+ or
 * x- is theoretically zero if the other is in the bases. */
bool check_lp_simplex_free(double diff, double c_free, int num_trial)
{
  zMat a;
  zVec b, c, x, r, p;
  double v, cost, cost_ref;
  const int n = 8, m = 20, np = 4;
  const double tol = 1.0e-8;
  const double tol_cost = 1.0e-2; /* round-off errors of b are magnified by nearly parallel constraints */
  int i, j, k;
  bool result = true;

  a = zMatAlloc( m, 2*n+m );
  b = zVecAlloc( m );
  c = zVecAlloc( 2*n+m );
  x = zVecAlloc( 2*n+m );
  r = zVecAlloc( m );
  p = zVecAlloc( n ); /* a feasible point */
  zVecSetAll( c, 1 );
  zRawVecSetAll( zVecBuf(c), 2*n, c_free ); /* costs of x+ and x- */
  for( k=0; k<num_trial; k++ ){
    zVecRandUniform( p, -10, 10 );
    for( cost_ref=0, j=0; j<n; j++ ) cost_ref += c_free * fabs( zVecElemNC(p,j) );
    for( i=0; i<m; i++ ){
      for( v=0, j=0; j<n; j++ ){ /* x+ and x- are put alternately */
        zMatSetElemNC( a, i, 2*j, i >= np && i < 2*np ? -zMatElemNC(a,i-np,2*j) + zRandF(-diff,diff) : zRandF(-1,1) );
        zMatSetElemNC( a, i, 2*j+1, -zMatElemNC(a,i,2*j) );
        v += zMatElemNC(a,i,2*j) * zVecElemNC(p,j);
      }
      zMatSetElemNC( a, i, 2*n+i, -1 );
      zVecSetElemNC( b, i, i < 2*np ? v : v - zRandF(0.1,5) );
      cost_ref += v - zVecElemNC(b,i);
    }
    if( !zLPSolveSimplex( a, b, c, x, &cost ) ){
      result = false;
      continue;
    }
    zMulMatVec( a, x, r );
    zVecSubDRC( r, b );
    if( !zVecIsTol( r, tol ) || zVecElemMin( x, NULL ) < -tol || cost > cost_ref + tol_cost ) result = false;
  }
  zMatFree( a );
  zVecFreeAtOnce( 5, b, c, x, r, p );
  return result;
}

void assert_lp_simplex_free(void)
{
  const int num = 500;
  bool result, result_cost, result_unbounded;
  double a_array[] = { 1, -1, 1 };
  zMat a;
  zVec b, c, x;

  result = check_lp_simplex_free( 1.0e-6, 0, num ) && check_lp_simplex_free( 1.0e-7, 0, num ) &&
           check_lp_simplex_free( 1.0e-8, 0, num );
  result_cost = check_lp_simplex_free( 1.0e-6, 0.01, num ) && check_lp_simplex_free( 1.0e-7, 0.01, num );
  /* unbounded if the sum of costs of x+ and x- is negative */
  a = zMatCloneArray( a_array, 1, 3 );
  b = zVecCreateList( 1, 1.0 );
  c = zVecCreateList( 3, 1.0, -2.0, 1.0 );
  x = zVecAlloc( 3 );
  zEchoOff();
  result_unbounded = !zLPSolveSimplex( a, b, c, x, NULL );
  zEchoOn();
  zMatFree( a );
  zVecFreeAtOnce( 3, b, c, x );
  zAssert( zLPSolveSimplex (free variables under nearly parallel constraints), result );
  zAssert( zLPSolveSimplex (free variables with costs under nearly parallel constraints), result_cost );
  zAssert( zLPSolveSimplex (unbounded free variable), result_unbounded );
}

void assert_lp_simplex_degenerate(void)
{
  double a_array[] = {
    1, 0, 0, 0.25, -8, -1, 9,
    0, 1, 0, 0.5, -12, -0.5, 3,
    0, 0, 1, 0, 0, 1, 0 };
  double b_array[] = { 0, 0, 1 };
  double c_array[] = { 0, 0, 0, -0.75, 20, -0.5, 6 };
  double ans_array[] = { 0.75, 0, 0, 1, 0, 1, 0 };
  zMat a;
  zVec b, c, ans, x;
  double cost;
  bool result;

  a = zMatCloneArray( a_array, 3, 7 );
  b = zVecCloneArray( b_array, 3 );
  c = zVecCloneArray( c_array, 7 );
  ans = zVecCloneArray( ans_array, 7 );
  x = zVecAlloc( 7 );
  result = zLPSolveSimplex( a, b, c, x, &cost ) && zVecEqual( x, ans, zTOL ) && zIsTiny( cost + 1.25 );
  zMatFree( a );
  zVecFreeAtOnce( 4, b, c, ans, x );
  zAssert( zLPSolveSimplex (degenerate case), result );
}

/* the dual problem of finding the Chebyshev center of a convex polyhedron given by planes n_i^T p <= b_i:
 *  min_y sum_i b_i y_i subject to sum_i n_i y_i = 0, sum_i y_i = 1, y >= 0,
 * which is always feasible and bounded, while the first stage is highly degenerate due to the zero
 * right-hand sides. The planes are given in the orders with which the first stage had failed. */
bool check_lp_simplex_phase1_degenerate(double plane[][4], int m, double cost_ans)
{
  zMat a;
  zVec b, c, y;
  double cost;
  int i, k;
  bool result;

  a = zMatAlloc( 4, m );
  b = zVecAlloc( 4 );
  c = zVecAlloc( m );
  y = zVecAlloc( m );
  for( i=0; i<m; i++ ){
    for( k=0; k<3; k++ ) zMatSetElemNC( a, k, i, plane[i][k] );
    zMatSetElemNC( a, 3, i, 1 );
    zVecSetElemNC( c, i, plane[i][3] );
  }
  zVecSetElemNC( b, 3, 1 );
  result = zLPSolveSimplex( a, b, c, y, &cost ) && zIsTol( cost - cost_ans, 1.0e-9 );
  zMatFree( a );
  zVecFreeAtOnce( 3, b, c, y );
  return result;
}

void assert_lp_simplex_phase1_degenerate(void)
{
  /* sum of artificial variables slightly negative due to round-off errors at the end of the first stage */
  double plane_a[][4] = {
    { 0.96494313882324723, 0.2622336092626032, -0.010875339583111678, 6.2079195191897485 },
    { 0.26245631420925014, -0.96429270582924209, 0.035443766958578427, 3.6267152327226619 },
    { 0.0011924636982437577, 0.037055521283540199, 0.99931249685608026, 2.7163377369242627 },
    { -0.96494313882320759, -0.26223360926273737, 0.010875339583383747, 1.2597660690754349 },
    { -0.26245631420928095, 0.96429270582923488, -0.03544376695854614, 3.8409703555421162 },
    { -0.0011924636982493381, -0.037055521283536889, -0.99931249685608048, 4.7513478513408289 },
    { 0.26245631420913257, -0.9642927058292764, 0.035443766958515865, 3.8409703555418813 },
    { 0.96494313882321614, 0.262233609262711, -0.010875339583265196, 1.2597660690780996 },
    { 0.0011924636981276433, 0.037055521283503978, 0.99931249685608181, 4.7513478513416496 },
    { -0.96494313882324678, -0.26223360926259448, 0.010875339583346556, 6.207919519186877 },
    { -0.0011924636981317173, -0.037055521283505088, -0.99931249685608181, 2.7163377369234478 },
    { -0.2624563142091636, 0.96429270582926252, -0.03544376695866483, 3.6267152327236136 },
  };
  /* cost of the first stage accumulated through the iteration vanishing earlier than the actual one */
  double plane_b[][4] = {
    { -0.88633949936337286, 0.46303591761415197, 0.00017569150749438214, 1.3136506596329022e-06 },
    { -0.88633949936337286, 0.46303591761415203, 0.00017569150749423526, 1.7278006597093337e-06 },
    { -0.88633949936337286, 0.46303591761415203, 0.00017569150749440992, 1.3136506596329025e-06 },
    { -0.88633949936337286, 0.46303591761415208, 0.00017569150749430687, 1.7278006597093339e-06 },
    { -0.46303595080848536, -0.88633944453814451, -0.00031195303412649586, 4.974630830350837e-07 },
    { -0.46303595080848525, -0.88633944453814451, -0.00031195303412648187, 2.543988236307153e-06 },
    { -0.4630359508084852, -0.88633944453814451, -0.00031195303412651586, 4.974630830350836e-07 },
    { -1.1276853753298784e-05, 0.00035784778031415363, -0.99999993590889735, 9.3515173810113384e-07 },
    { -1.1276853753279256e-05, 0.00035784778031417358, -0.99999993590889735, 2.1062995812411026e-06 },
    { 1.1276853753311428e-05, -0.00035784778031411183, 0.99999993590889735, 9.3515173810113405e-07 },
    { 1.127685375334088e-05, -0.00035784778031420583, 0.99999993590889735, 2.106299581241103e-06 },
    { 0.46303595080848525, 0.88633944453814428, 0.00031195303412648632, 4.9746308303508392e-07 },
    { 0.46303595080848525, 0.88633944453814451, 0.00031195303412642197, 2.543988236307153e-06 },
    { 0.46303595080848547, 0.88633944453814451, 0.00031195303412640853, 4.9746308303508402e-07 },
    { 0.46303595080848553, 0.88633944453814451, 0.00031195303412661539, 2.5439882363071534e-06 },
    { 0.88633949936337286, -0.46303591761415219, -0.00017569150749427212, 1.7278006597093346e-06 },
    { 0.88633949936337286, -0.46303591761415203, -0.00017569150749428822, 1.3136506596329031e-06 },
    { 0.88633949936337308, -0.46303591761415197, -0.00017569150749397337, 1.727800659709335e-06 },
  };

  zAssert( zLPSolveSimplex (degenerate first stage with negative sum of artificial variables),
    check_lp_simplex_phase1_degenerate( plane_a, sizeof(plane_a)/sizeof(*plane_a), 1.2597660690770649 ) );
  zAssert( zLPSolveSimplex (degenerate first stage with inaccurate accumulated cost),
    check_lp_simplex_phase1_degenerate( plane_b, sizeof(plane_b)/sizeof(*plane_b), 4.974630830350836e-07 ) );
}

/* inequality constraints a x >= b on free variables x with many more constraints than variables, which
 * are converted to equality constraints [a -a -I] [x+ x- s]^T = b on non-negative variables, as the
 * active set method for quadratic programming does. the first stage needs many more iterations than the
 * number of columns of the tableau. */
void assert_lp_feasible_base_many_constraints(void)
{
  zMat a, a_eq;
  zVec b, x, x_eq;
  const int n = 50, m = 300, n_active = 25;
  const double tol = 1.0e-8;
  int i, num_trial = 5;
  bool result = true;

  a = zMatAlloc( m, n );
  a_eq = zMatAlloc( m, 2*n+m );
  b = zVecAlloc( m );
  x = zVecAlloc( n );
  x_eq = zVecAlloc( 2*n+m );
  if( !a || !a_eq || !b || !x || !x_eq ) goto TERMINATE;
  for( ; num_trial>0; num_trial-- ){
    zMatRandUniform( a, -1, 1 );
    zVecRandUniform( x, -10, 10 );
    zMulMatVec( a, x, b );
    for( i=n_active; i<m; i++ ) /* inactive constraints at x */
      zVecElemNC(b,i) -= zRandF( 1, 10 ) * zRawVecNorm( zMatRowBufNC(a,i), n );
    zMatZero( a_eq );
    for( i=0; i<m; i++ ){
      zRawVecCopy( zMatRowBufNC(a,i), zMatRowBufNC(a_eq,i), n );
      zRawVecRev( zMatRowBufNC(a,i), zMatRowBufNC(a_eq,i)+n, n );
      zMatSetElemNC( a_eq, i, 2*n+i, -1 );
    }
    if( !zLPFeasibleBase( a_eq, b, x_eq ) || !check_lp_feasible( a_eq, b, x_eq, tol ) ){
      eprintf( ">> failure case detected <<\n" );
      result = false;
    }
  }
 TERMINATE:
  zMatFreeAtOnce( 2, a, a_eq );
  zVecFreeAtOnce( 3, b, x, x_eq );
  zAssert( zLPFeasibleBase (many inequality constraints on free variables), result );
}

/* generate an infeasible problem from a regular problem with m equality constraints, where a copy of
 * the first constraint with a different constant is appended. */
bool generate_lp_inconsistent(int n, int m, zVec *c, zMat *a, zVec *b)
{
  zMat a0;
  zVec b0, ans;
  int i, j;

  if( !generate_lp( n, m, c, &a0, &b0, &ans ) ) return false;
  *a = zMatAlloc( m+1, n );
  *b = zVecAlloc( m+1 );
  if( *a && *b ){
    for( i=0; i<m; i++ ){
      for( j=0; j<n; j++ )
        zMatSetElemNC( *a, i, j, zMatElemNC(a0,i,j) );
      zVecSetElemNC( *b, i, zVecElemNC(b0,i) );
    }
    for( j=0; j<n; j++ )
      zMatSetElemNC( *a, m, j, zMatElemNC(a0,0,j) );
    zVecSetElemNC( *b, m, zVecElemNC(b0,0) + 1 + fabs( zVecElemNC(b0,0) ) );
  }
  zMatFree( a0 );
  zVecFreeAtOnce( 2, b0, ans );
  if( !*a || !*b ){
    zMatFree( *a );
    zVecFreeAtOnce( 2, *b, *c );
    return false;
  }
  return true;
}

/* an estimate of the error of the answer of zLPSolvePDIP_PC() for a problem with the answer ans, which
 * is based on the termination condition that the norm of the residual of the constraints and the duality
 * gap are not greater than zTOL times |b| and |c||x|, respectively. Let B and N be the columns
 * of a corresponding to the basic and the non-basic variables, respectively. The error of the non-basic
 * variables dxN is bounded by the duality gap divided by the dual slack variables z_N = c_N - N^T y, where
 * y satisfies B^T y = c_B, and the error of the basic variables is bounded by B^+ ( rp - N dxN ). */
double lp_pdip_err_bound(zMat a, zVec b, zVec c, zVec ans)
{
  zMat bm, nm, bp, bpn;
  zVec y, cb, zn;
  int i, j, kb, kn, nb;
  double gap, dxn = 0, bound = HUGE_VAL;

  for( nb=0, j=0; j<zVecSizeNC(ans); j++ )
    if( zVecElemNC(ans,j) > 0 ) nb++;
  bm = zMatAlloc( zMatRowSizeNC(a), nb );
  nm = zMatAlloc( zMatRowSizeNC(a), zVecSizeNC(ans)-nb );
  bp = zMatAlloc( nb, zMatRowSizeNC(a) );
  bpn = zMatAlloc( nb, zVecSizeNC(ans)-nb );
  y = zVecAlloc( zMatRowSizeNC(a) );
  cb = zVecAlloc( nb );
  zn = zVecAlloc( zVecSizeNC(ans)-nb );
  if( !bm || !nm || !bp || !bpn || !y || !cb || !zn ) goto TERMINATE;
  for( kb=kn=0, j=0; j<zVecSizeNC(ans); j++ )
    if( zVecElemNC(ans,j) > 0 ){
      for( i=0; i<zMatRowSizeNC(a); i++ ) zMatSetElemNC( bm, i, kb, zMatElemNC(a,i,j) );
      zVecSetElemNC( cb, kb++, zVecElemNC(c,j) );
    } else{
      for( i=0; i<zMatRowSizeNC(a); i++ ) zMatSetElemNC( nm, i, kn, zMatElemNC(a,i,j) );
      zVecSetElemNC( zn, kn++, zVecElemNC(c,j) );
    }
  if( zMatMPInv( bm, bp ) < 0 ) goto TERMINATE;
  zMulMatTVec( bp, cb, y ); /* B^T y = c_B */
  for( j=0; j<zVecSizeNC(zn); j++ )
    for( i=0; i<zMatRowSizeNC(nm); i++ )
      zVecElemNC(zn,j) -= zMatElemNC(nm,i,j) * zVecElemNC(y,i);
  zMulMatMat( bp, nm, bpn );
  gap = zTOL * zVecNorm(c) * zVecNorm(ans);
  for( j=0; j<zVecSizeNC(zn); j++ ) dxn += 1 / zSqr( zVecElemNC(zn,j) );
  dxn = gap * sqrt( dxn );
  bound = dxn * ( 1 + zMatNorm(bpn) ) + zMatNorm(bp) * zTOL * zVecNorm(b);
 TERMINATE:
  zMatFreeAtOnce( 4, bm, nm, bp, bpn );
  zVecFreeAtOnce( 3, y, cb, zn );
  return bound;
}

/* solve a problem by zLPSolvePDIP_PC() and check if the error of the answer is within the estimate
 * by lp_pdip_err_bound() with a safety factor. */
bool check_lp_pdip(zMat a, zVec b, zVec c, zVec ans, zVec x)
{
  double cost, err, bound;
  const double safety = 10;

  if( !zLPSolvePDIP_PC( a, b, c, x, &cost ) ){
    eprintf( ">> failure case detected (unsolved) <<\n" );
    return false;
  }
  if( ( err = zVecDist( x, ans ) ) > safety * ( bound = lp_pdip_err_bound( a, b, c, ans ) ) ){
    eprintf( ">> failure case detected (error %g > estimate %g) <<\n", err, bound );
    return false;
  }
  return true;
}

/* check a problem with 6 constraints including a redundant one and 10 variables given by arrays. */
bool check_lp_pdip_array(double a_array[], double b_array[], double c_array[], double ans_array[])
{
  zMat a;
  zVec b, c, ans, x;
  bool result;

  a = zMatCloneArray( a_array, 6, 10 );
  b = zVecCloneArray( b_array, 6 );
  c = zVecCloneArray( c_array, 10 );
  ans = zVecCloneArray( ans_array, 10 );
  x = zVecAlloc( 10 );
  result = check_lp_pdip( a, b, c, ans, x );
  zMatFree( a );
  zVecFreeAtOnce( 4, b, c, ans, x );
  return result;
}

/* problems with redundant equality constraints which had failed. */
void assert_lp_pdip_redundant_failed(void)
{
  /* a redundant row almost vanishing due to cancellation, which had been regarded as independent */
  double a1[] = {
    -3291622.2380959634, -3292446.2308720164, 2982993.2125391704, 1118715.9192807737, 628759.77113635058,
    -221902.9329566299, 1405237.7740553941, 871564.17950541514, 1385806.3122746604, -476923.08506050362,
    -3249453.8164676512, -1223020.3137905777, -1012089.1172441345, -2829257.7139462121, -1692277.0239148345,
    559446.75641156465, 1638830.8043515079, -2717789.7688900693, -3328638.865187319, 701335.41887625598,
    411281.40031368664, -3351805.6169664292, 2892923.1442787545, -1280378.5321808185, 2323920.5593828941,
    610161.02366717311, 1873637.3715491497, -2518484.9977638307, -2737732.218449343, 1139755.0544361859,
    70.799156657294375, 70.816879831062607, -64.160887393655571, -24.062343092324316, -13.52392781317579,
    4.7728868552760444, -30.225111543379782, -18.746382305667609, -29.807162274871594, 10.258088495669398,
    2879859.865117149, 1984803.1369880326, -2349696.2984542968, 1703888.4523760588, -2510206.8255598592,
    -1647253.7461946819, -1930167.7270310218, 19831.092585747803, 3113668.7954153852, 350331.37884698767,
    2581083.7128676949, -3277219.7424296676, 2979153.085130936, 1773895.7421478441, 1472670.1117188027,
    -2777301.1671877312, -725986.91041528748, 2366368.2318607792, -1974950.8602933816, 2131382.1015138892 };
  double b1[] = {
    29549946.369337324, -25311472.180680066, 24464975.629250824, -635.58668974531997, -27620546.327861235,
    47799717.971712358 };
  double c1[] = {
    11.442419476008045, 15.335681415139867, -3.654296821593281, -1.1865127851534545, 6.9888131595041774,
    7.2408626821499027, 1.8313785959168234, 5.2319000100105244, 6.4687284114961336, -2.2408957904829077 };
  double ans1[] = {
    0, 0, 8.2301690471894506, 0.04872282968105815, 3.8032848373528765,
    0, 0, 4.6323813345824325, 0, 3.1113385556059283 };
  /* a large Lagrange multiplier, which had loosened the criterion of the duality gap */
  double a2[] = {
    684140.71017541212, -869784.95183369133, 808318.22759007534, 726115.1492067643, 626565.10155827913,
    951188.20132533589, 260594.15838833156, -54323.454496131671, 360082.12811912695, 469902.28555995668,
    -1110600.4752290654, 172880.55285686423, 761451.99183734064, -1062267.192370343, 832546.42883215297,
    -597582.09738763759, 145403.13596427464, 203135.08236254158, -65683.448331885375, -532976.97199433285,
    929540.64623856009, -933870.91237418877, -5779.5385590747965, -579841.14321709878, 468995.42564875772,
    1100358.670800088, -369022.95781080081, -183406.62596772701, 124784.44372696559, 92345.856646088912,
    -29.081077217590117, 12.036465342938273, -31.231823324912565, -28.704907549667027, -21.158256175370138,
    -30.003074888575203, -14.439137955545416, -17.761287152904082, -2.5169016030788187, 9.0792627162999171,
    -840490.15156424884, -71697.055408912391, -1019652.947348703, 998116.26409619453, 11598.841543335759,
    -470450.30175883422, 589263.52123655414, -680634.46238475235, 654663.71158574754, 771293.04443660914,
    -780707.53411060083, 323129.68006594887, -838446.2374393089, -770608.92285029311, -568012.31540220289,
    -805459.38641595829, -387631.5758048385, -476817.64303375816, -67568.475178427892, 243740.93001264043 };
  double b2[] = {
    13971703.845167639, -1812497.5383996088, 5809676.8816879205, -382.0312799753321, 7065159.8217235804,
    -10255971.479703454 };
  double c2[] = {
    1.0104805098572849, 39.9256758996084, 17.620580785307219, 12.754355011706501, -16.986940684662802,
    -19.937318661660161, 2.0218992388875821, 33.377151066949907, -18.342223609590974, -35.348190016246711 };
  double ans2[] = {
    0, 0.91234648388632256, 0, 0, 4.6189918659205995,
    6.8885114385952502, 9.8271191026612925, 0, 0, 5.8692826740139363 };

  zAssert( zLPSolvePDIP_PC (redundant constraint almost vanishing due to cancellation),
    check_lp_pdip_array( a1, b1, c1, ans1 ) );
  zAssert( zLPSolvePDIP_PC (redundant constraint with a large Lagrange multiplier),
    check_lp_pdip_array( a2, b2, c2, ans2 ) );
}

void assert_lp_pdip(void)
{
  zMat a;
  zVec c, b, ans, x;
  double cost;
  const int n = 10, m = 5, num_trial = 100;
  int i;
  bool result_regular = true, result_scale = true, result_redundant = true, result_unsolvable = true;

  for( i=0; i<num_trial; i++ ){
    if( !generate_lp( n, m, &c, &a, &b, &ans ) ) return;
    if( !( x = zVecAlloc( n ) ) ) break;
    if( !check_lp_pdip( a, b, c, ans, x ) ) result_regular = false;
    /* scaled cost and constraints */
    zVecMulDRC( c, pow( 10, zRandF( -6, 6 ) ) );
    zMatMulDRC( a, pow( 10, zRandF( -6, 6 ) ) );
    zVecMulDRC( ans, pow( 10, zRandF( -6, 6 ) ) );
    zMulMatVec( a, ans, b );
    if( !check_lp_pdip( a, b, c, ans, x ) ) result_scale = false;
    zMatFree( a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zLPSolvePDIP_PC (regular case), result_regular );
  zAssert( zLPSolvePDIP_PC (scaled case), result_scale );

  for( i=0; i<num_trial; i++ ){
    if( !generate_lp_redundant( n, m, zRandI( 1, 3 ), pow( 10, zRandF( -6, 6 ) ), &c, &a, &b, &ans ) ) return;
    if( !( x = zVecAlloc( n ) ) ) break;
    if( !check_lp_pdip( a, b, c, ans, x ) ) result_redundant = false;
    zMatFree( a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zLPSolvePDIP_PC (redundant equality constraints), result_redundant );

  /* inconsistent redundant constraints, where the last row is a copy of the first one */
  for( i=0; i<num_trial; i++ ){
    if( !generate_lp_inconsistent( n, m, &c, &a, &b ) ) return;
    if( !( x = zVecAlloc( n ) ) ) break;
    zEchoOff();
    if( zLPSolvePDIP_PC( a, b, c, x, &cost ) ){
      eprintf( ">> infeasible problem solved <<\n" );
      result_unsolvable = false;
    }
    zEchoOn();
    zMatFree( a );
    zVecFreeAtOnce( 3, c, b, x );
  }

  /* unbounded problem: min. -x2 subject to x1 - x2 = 1, x >= 0 */
  a = zMatCreateList( 1, 2, 1.0, -1.0 );
  b = zVecCreateList( 1, 1.0 );
  c = zVecCreateList( 2, 0.0, -1.0 );
  x = zVecAlloc( 2 );
  zEchoOff();
  if( zLPSolvePDIP_PC( a, b, c, x, &cost ) ) result_unsolvable = false;
  /* infeasible problem: min. x1 + x2 subject to x1 + x2 = -1, x >= 0 */
  zMatSetElemNC( a, 0, 1, 1.0 );
  zVecSetElemNC( b, 0, -1.0 );
  zVecSetElemNC( c, 0, 1.0 );
  zVecSetElemNC( c, 1, 1.0 );
  if( zLPSolvePDIP_PC( a, b, c, x, &cost ) ) result_unsolvable = false;
  zEchoOn();
  zMatFree( a );
  zVecFreeAtOnce( 3, b, c, x );
  zAssert( zLPSolvePDIP_PC (infeasible and unbounded cases), result_unsolvable );
}

bool test_lp_megiddo_dyer(int num_test, int num_constraint)
{
  zLPMegiddoDyer lp;
  double x1, x2, cost;
  double x1_ans, x2_ans, cost_ans;
  int i, j;
  double theta;
  bool result1, result2;
  const double tol = 1.0e-10;

  for( i=0; i<num_test; i++ ){
    zLPMegiddoDyerInit( &lp );
    zLPMegiddoDyerSetCostCoefficient( &lp, zRandF(-5,5), zRandF(-5,5) );
    for( j=0; j<num_constraint; j++ ){
      theta = zRandF( -zPI, zPI );
      zLPMegiddoDyerAddConstraint( &lp, cos(theta), sin(theta), 5 + 5*cos(theta) );
    }
    result1 = zLPMegiddoDyerSolveDirect( &lp, &x1_ans, &x2_ans, &cost_ans );
    result2 = zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
    zLPMegiddoDyerDestroy( &lp );
    if( !result1 && !result2 ) continue;
    if( !zEqual( x1, x1_ans, tol ) || !zEqual( x2, x2_ans, tol ) ){
      eprintf( "solution         : (x1*,x2*)=(%g,%g) (cost = %g)\n", x1, x2, cost );
      eprintf( "solution (direct): (x1*,x2*)=(%g,%g) (cost = %g)\n", x1_ans, x2_ans, cost_ans );
      return false;
    }
  }
  return true;
}

/* compare the solution of Megiddo-Dyer algorithm with that of simplex method, where the problem
 * with unbounded variables is converted to the standard form for the latter. */
bool test_lp_megiddo_dyer_simplex(int num_test, int num_constraint)
{
  zLPMegiddoDyer lp;
  zMat a, as;
  zVec b, c, x, cs, xs;
  double x1, x2, cost, x1_ans = 0, x2_ans = 0, cost_ans;
  int i, j;
  double theta;
  bool result1, result2, ret = false;
  const double tol = 1.0e-8; /* relative tolerance */

  a = zMatAlloc( num_constraint, 2 );
  b = zVecAlloc( num_constraint );
  c = zVecAlloc( 2 );
  x = zVecAlloc( 2 );
  if( !a || !b || !c || !x ) goto TERMINATE;
  for( i=0; i<num_test; i++ ){
    zLPMegiddoDyerInit( &lp );
    zVecSetElemNC( c, 0, zRandF(-5,5) );
    zVecSetElemNC( c, 1, zRandF(-5,5) );
    zLPMegiddoDyerSetCostCoefficient( &lp, zVecElemNC(c,0), zVecElemNC(c,1) );
    for( j=0; j<num_constraint; j++ ){
      theta = zRandF( -zPI, zPI );
      zMatSetElemNC( a, j, 0, cos(theta) );
      zMatSetElemNC( a, j, 1, sin(theta) );
      zVecSetElemNC( b, j, 5 + 5*cos(theta) );
      zLPMegiddoDyerAddConstraint( &lp, zMatElemNC(a,j,0), zMatElemNC(a,j,1), zVecElemNC(b,j) );
    }
    result1 = zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
    zLPMegiddoDyerDestroy( &lp );
    if( !zLPUnb2Std( a, c, x, &as, &cs, &xs ) ) goto TERMINATE;
    if( ( result2 = zLPSolveSimplex( as, b, cs, xs, &cost_ans ) ) ){
      x1_ans = zVecElemNC(xs,0) - zVecElemNC(xs,2);
      x2_ans = zVecElemNC(xs,1) - zVecElemNC(xs,3);
    }
    zMatFree( as );
    zVecFreeAtOnce( 2, cs, xs );
    if( !result1 && !result2 ) continue;
    if( result1 != result2 ||
        sqrt( zSqr(x1-x1_ans) + zSqr(x2-x2_ans) ) > tol * ( 1 + sqrt( zSqr(x1) + zSqr(x2) ) ) ){
      eprintf( "solution          : (x1*,x2*)=(%g,%g) (cost = %g)\n", x1, x2, cost );
      eprintf( "solution (simplex): (x1*,x2*)=(%g,%g) (cost = %g)\n", x1_ans, x2_ans, cost_ans );
      goto TERMINATE;
    }
  }
  ret = true;
 TERMINATE:
  zMatFree( a );
  zVecFreeAtOnce( 3, b, c, x );
  return ret;
}

/* the extreme point of a convex polygon inscribed in a circle in a direction, where the edges of the
 * polygon are given as constraints in the order along the boundary (shuffle=false) or in a random order
 * (shuffle=true). Pairs of constraints are often resolved at once by the region of x, after which the
 * remaining constraints have to be paired again. The solution is compared with that by the direct method. */
bool test_lp_megiddo_dyer_polygon(int num_test, int num_vert, bool shuffle)
{
  zLPMegiddoDyer lp;
  double theta[100], edge[100][3], r, phi, x1, x2, cost, x1_ans, x2_ans, cost_ans;
  int i, j, k;
  bool result, result_ans;
  const double tol = 1.0e-10;

  for( i=0; i<num_test; i++ ){
    for( j=0; j<num_vert; j++ ) theta[j] = zRandF( -zPI, zPI );
    for( j=1; j<num_vert; j++ ) /* vertices in counterclockwise order */
      for( k=j; k>0 && theta[k-1]>theta[k]; k-- ) zSwap( double, theta[k-1], theta[k] );
    r = zRandF( 0.5, 2 );
    for( j=0; j<num_vert; j++ ){ /* the edge from the j-th vertex to the next */
      phi = 0.5 * ( theta[j] + theta[(j+1)%num_vert] + ( j == num_vert-1 ? zPIx2 : 0 ) );
      edge[j][0] = cos( phi );
      edge[j][1] = sin( phi );
      edge[j][2] = r * cos( phi - theta[j] );
    }
    if( shuffle )
      for( j=num_vert-1; j>0; j-- ){
        k = zRandI( 0, j );
        zSwap( double, edge[j][0], edge[k][0] );
        zSwap( double, edge[j][1], edge[k][1] );
        zSwap( double, edge[j][2], edge[k][2] );
      }
    for( k=0; k<2; k++ ){
      zLPMegiddoDyerInit( &lp );
      zLPMegiddoDyerSetCostCoefficient( &lp, zRandF(-1,1), k == 0 ? 1 : -1 );
      for( j=0; j<num_vert; j++ )
        zLPMegiddoDyerAddConstraint( &lp, edge[j][0], edge[j][1], edge[j][2] );
      result_ans = zLPMegiddoDyerSolveDirect( &lp, &x1_ans, &x2_ans, &cost_ans );
      result = zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
      zLPMegiddoDyerDestroy( &lp );
      if( !result && !result_ans ) continue; /* unbounded polygon */
      if( result != result_ans || !zEqual( cost, cost_ans, tol ) ){
        eprintf( "solution         : (x1*,x2*)=(%g,%g) (cost = %g)\n", x1, x2, cost );
        eprintf( "solution (direct): (x1*,x2*)=(%g,%g) (cost = %g)\n", x1_ans, x2_ans, cost_ans );
        return false;
      }
    }
  }
  return true;
}

/* the extreme point of a convex polygon inscribed in a circle, where the problem is solved every time
 * an edge is added as a constraint in a random order. The constraints are initially an equilateral
 * triangle containing the circle in order for the problem to be bounded. Since the problem is kept by
 * the solver, the solution has to be the same with that by the direct method of the same problem and
 * that of the second trial. */
bool test_lp_megiddo_dyer_incremental(int num_test, int num_vert)
{
  zLPMegiddoDyer lp;
  double theta[100], edge[100][3], r, phi, x1, x2, cost, x1_ans, x2_ans, cost_ans, x1_2, x2_2, cost_2;
  int i, j, k;
  bool result, result_ans, result_2;
  const double tol = 1.0e-10;

  for( i=0; i<num_test; i++ ){
    for( j=0; j<num_vert; j++ ) theta[j] = zRandF( -zPI, zPI );
    for( j=1; j<num_vert; j++ ) /* vertices in counterclockwise order */
      for( k=j; k>0 && theta[k-1]>theta[k]; k-- ) zSwap( double, theta[k-1], theta[k] );
    r = zRandF( 0.5, 2 );
    for( j=0; j<num_vert; j++ ){ /* the edge from the j-th vertex to the next */
      phi = 0.5 * ( theta[j] + theta[(j+1)%num_vert] + ( j == num_vert-1 ? zPIx2 : 0 ) );
      edge[j][0] = cos( phi );
      edge[j][1] = sin( phi );
      edge[j][2] = r * cos( phi - theta[j] );
    }
    for( j=num_vert-1; j>0; j-- ){
      k = zRandI( 0, j );
      zSwap( double, edge[j][0], edge[k][0] );
      zSwap( double, edge[j][1], edge[k][1] );
      zSwap( double, edge[j][2], edge[k][2] );
    }
    zLPMegiddoDyerInit( &lp );
    zLPMegiddoDyerSetCostCoefficient( &lp, zRandF(-1,1), zRandI(0,1) ? 1 : -1 );
    phi = zRandF( -zPI, zPI );
    for( j=0; j<3; j++ )
      zLPMegiddoDyerAddConstraint( &lp, cos( phi + zPIx2*j/3 ), sin( phi + zPIx2*j/3 ), 2 * r );
    for( j=0; j<num_vert; j++ ){
      zLPMegiddoDyerAddConstraint( &lp, edge[j][0], edge[j][1], edge[j][2] );
      result = zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
      result_2 = zLPMegiddoDyerSolve( &lp, &x1_2, &x2_2, &cost_2 );
      result_ans = zLPMegiddoDyerSolveDirect( &lp, &x1_ans, &x2_ans, &cost_ans );
      if( zListSize(&lp.clist) != j + 4 ){
        eprintf( "constraints lost: %d / %d\n", zListSize(&lp.clist), j + 4 );
        zLPMegiddoDyerDestroy( &lp );
        return false;
      }
      if( !result || !result_ans || !result_2 || !zEqual( cost, cost_ans, tol ) || cost != cost_2 ){
        eprintf( "solution         : (x1*,x2*)=(%g,%g) (cost = %g)\n", x1, x2, cost );
        eprintf( "solution (again) : (x1*,x2*)=(%g,%g) (cost = %g)\n", x1_2, x2_2, cost_2 );
        eprintf( "solution (direct): (x1*,x2*)=(%g,%g) (cost = %g)\n", x1_ans, x2_ans, cost_ans );
        zLPMegiddoDyerDestroy( &lp );
        return false;
      }
    }
    zLPMegiddoDyerDestroy( &lp );
  }
  return true;
}

/* problems with almost vertical boundaries, namely, constraints with tiny coefficients of the second
 * variable. The solution is compared with that found by the direct method. */
bool test_lp_megiddo_dyer_steep(int num_test, int num_constraint)
{
  zLPMegiddoDyer lp;
  double phi, x1, x2, cost, x1_ans, x2_ans, cost_ans;
  int i, j;
  bool result, result_ans;
  const double tol = 1.0e-10;

  for( i=0; i<num_test; i++ ){
    zLPMegiddoDyerInit( &lp );
    zLPMegiddoDyerSetCostCoefficient( &lp, zRandF(-1,1), zRandI(0,1) ? 1 : -1 );
    phi = zRandF( -zPI, zPI );
    for( j=0; j<3; j++ ) /* the feasible region is bounded, and includes the origin */
      zLPMegiddoDyerAddConstraint( &lp, cos( phi + zPIx2*j/3 ), sin( phi + zPIx2*j/3 ), 2 );
    for( j=0; j<num_constraint; j++ ){
      phi = j < 2 ? ( zRandI(0,1) ? 0 : zPI ) + ( zRandI(0,1) ? 1 : -1 ) * pow( 10, zRandF(-11,-3) ) : zRandF( -zPI, zPI );
      zLPMegiddoDyerAddConstraint( &lp, cos(phi), sin(phi), zRandF( 0.5, 1 ) );
    }
    result = zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
    result_ans = zLPMegiddoDyerSolveDirect( &lp, &x1_ans, &x2_ans, &cost_ans );
    zLPMegiddoDyerDestroy( &lp );
    if( !result || !result_ans || !zEqual( cost, cost_ans, tol ) ){
      eprintf( "solution         : (x1*,x2*)=(%.10g,%.10g) (cost = %.10g)\n", x1, x2, cost );
      eprintf( "solution (direct): (x1*,x2*)=(%.10g,%.10g) (cost = %.10g)\n", x1_ans, x2_ans, cost_ans );
      return false;
    }
  }
  return true;
}

/* the solution does not depend on the order of setting the cost function and adding constraints. */
bool test_lp_megiddo_dyer_order(int num_test, int num_constraint)
{
  zLPMegiddoDyer lp1, lp2;
  double c1, c2, a[3], x1, x2, cost, y1, y2, cost2;
  int i, j;
  bool result1, result2;

  for( i=0; i<num_test; i++ ){
    zLPMegiddoDyerInit( &lp1 );
    zLPMegiddoDyerInit( &lp2 );
    c1 = zRandF(-5,5);
    c2 = zRandF(-5,5);
    zLPMegiddoDyerSetCostCoefficient( &lp1, c1, c2 );
    for( j=0; j<num_constraint; j++ ){
      a[0] = cos( ( a[2] = zRandF( -zPI, zPI ) ) );
      a[1] = sin( a[2] );
      a[2] = 5 + 5*a[0];
      zLPMegiddoDyerAddConstraint( &lp1, a[0], a[1], a[2] );
      zLPMegiddoDyerAddConstraint( &lp2, a[0], a[1], a[2] );
    }
    zLPMegiddoDyerSetCostCoefficient( &lp2, c1, c2 );
    zEchoOff();
    result1 = zLPMegiddoDyerSolve( &lp1, &x1, &x2, &cost );
    result2 = zLPMegiddoDyerSolve( &lp2, &y1, &y2, &cost2 );
    zEchoOn();
    zLPMegiddoDyerDestroy( &lp1 );
    zLPMegiddoDyerDestroy( &lp2 );
    if( result1 != result2 ) return false;
    if( result1 && ( x1 != y1 || x2 != y2 || cost != cost2 ) ) return false;
  }
  return true;
}

void assert_lp_megiddo_dyer(void)
{
  bool result;

  result = test_lp_megiddo_dyer( 100, 20 );
  zAssert( zLPMegiddoDyer (regular cases), result );
  result = test_lp_megiddo_dyer( 10, 5 );
  zAssert( zLPMegiddoDyer (likely unsolvable cases), result );
  result = test_lp_megiddo_dyer_simplex( 100, 20 );
  zAssert( zLPMegiddoDyer (comparison with simplex method), result );
  result = test_lp_megiddo_dyer_simplex( 10, 5 );
  zAssert( zLPMegiddoDyer (comparison with simplex method in likely unsolvable cases), result );
  result = test_lp_megiddo_dyer_polygon( 100, 20, false );
  zAssert( zLPMegiddoDyer (extreme points of convex polygons with ordered edges), result );
  result = test_lp_megiddo_dyer_polygon( 100, 20, true );
  zAssert( zLPMegiddoDyer (extreme points of convex polygons with shuffled edges), result );
  result = test_lp_megiddo_dyer_incremental( 100, 30 );
  zAssert( zLPMegiddoDyer (solved every time a constraint is added), result );
  result = test_lp_megiddo_dyer_steep( 1000, 8 );
  zAssert( zLPMegiddoDyer (almost vertical boundaries), result );
  result = test_lp_megiddo_dyer_order( 100, 20 );
  zAssert( zLPMegiddoDyer (cost function set after constraints are added), result );
}

/* the maximum sphere inscribed in the intersection of two boxes, the corresponding faces of which are
 * nearly parallel. The solution is known within the magnitude of the difference of the faces. */
bool check_lp_simplex_inscribed_sphere(void)
{
  zMat a, r;
  zVec b, c, y;
  double w[6], d, cost, ans, v;
  const int m = 12;
  const double tol = 1.0e-8;
  int i, j, k, num_trial = 2000;
  bool result = true;

  a = zMatAlloc( 4, m );
  r = zMatAllocSqr( 3 );
  b = zVecAlloc( 4 );
  c = zVecAlloc( m );
  y = zVecAlloc( m );
  if( !a || !r || !b || !c || !y ){
    result = false;
    goto TERMINATE;
  }
  zVecSetElemNC( b, 3, 1 );
  for( ; num_trial>0; num_trial-- ){
    for( i=0; i<3; i++ ){ /* orthonormal axes of the boxes */
      zRawVecRandUniform( zMatRowBufNC(r,i), 3, -1, 1 );
      for( k=0; k<2; k++ ) /* reorthogonalization */
        for( j=0; j<i; j++ )
          zRawVecCatDRC( zMatRowBufNC(r,i), -zRawVecInnerProd( zMatRowBufNC(r,i), zMatRowBufNC(r,j), 3 ), zMatRowBufNC(r,j), 3 );
      zRawVecDivDRC( zMatRowBufNC(r,i), zRawVecNorm( zMatRowBufNC(r,i), 3 ), 3 );
    }
    d = pow( 10, zRandF( -12, -9 ) );
    for( k=0; k<6; k++ ) w[k] = HUGE_VAL;
    for( i=0; i<m; i++ ){
      k = i % 6; /* the axis is k/2, and the direction is either positive or negative */
      for( j=0; j<3; j++ ){
        v = zMatElemNC(r,k/2,j);
        zMatSetElemNC( a, j, i, ( k % 2 ? -v : v ) + zRandF( -d, d ) );
      }
      zMatSetElemNC( a, 3, i, 1 );
      zVecSetElemNC( c, i, zRandF( 0.001, 1 ) * ( k / 2 == 0 ? 0.001 : 1 ) );
      if( zVecElemNC(c,i) < w[k] ) w[k] = zVecElemNC(c,i);
    }
    ans = 0.5 * zMin( zMin( w[0]+w[1], w[2]+w[3] ), w[4]+w[5] );
    if( !zLPSolveSimplex( a, b, c, y, &cost ) || !check_lp_feasible( a, b, y, tol ) ||
        !zIsTol( cost - ans, tol ) || !zIsTol( zVecInnerProd(c,y) - ans, tol ) ) result = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 2, a, r );
  zVecFreeAtOnce( 3, b, c, y );
  return result;
}

void assert_lp_simplex_inscribed_sphere(void)
{
  zAssert( zLPSolveSimplex (nearly parallel faces of polyhedra), check_lp_simplex_inscribed_sphere() );
}

int main(void)
{
  zRandInit();
  assert_lp_simplex();
  assert_lp_simplex_redundant();
  assert_lp_simplex_scaled();
  assert_lp_simplex_inscribed_sphere();
  assert_lp_feasible_base_parallel();
  assert_lp_feasible_base_contradictory();
  assert_lp_simplex_parallel();
  assert_lp_simplex_free();
  assert_lp_simplex_degenerate();
  assert_lp_simplex_phase1_degenerate();
  assert_lp_feasible_base_many_constraints();
  assert_lp_pdip();
  assert_lp_pdip_redundant_failed();
  assert_lp_megiddo_dyer();
  return 0;
}
