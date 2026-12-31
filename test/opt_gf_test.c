#include <zm/zm_opt.h>

#define N 200

/* test function with a record of evaluations */
typedef struct{
  double (* f)(const zVec,const zVec);
  zVec min, max;
  zVec opt;       /* optimum solution */
  double best;    /* minimum value evaluated */
  int count;      /* number of evaluations */
  bool is_inside; /* true if evaluated only within the range */
} test_func_t;

double test_func_eval(const zVec x, void *util)
{
  test_func_t *tf;
  double val;
  int i;

  tf = (test_func_t *)util;
  for( i=0; i<zVecSizeNC(x); i++ )
    if( zVecElemNC(x,i) < zVecElemNC(tf->min,i) || zVecElemNC(x,i) > zVecElemNC(tf->max,i) ) tf->is_inside = false;
  val = tf->f( x, tf->opt );
  if( val < tf->best ) tf->best = val;
  tf->count++;
  return val;
}

void test_func_reset(test_func_t *tf)
{
  tf->best = HUGE_VAL;
  tf->count = 0;
  tf->is_inside = true;
}

/* range with different widths of components, and an optimum solution in it */
void test_func_create(test_func_t *tf, int dim, double (* f)(const zVec,const zVec))
{
  int i;
  double w;

  tf->f = f;
  tf->min = zVecAlloc( dim );
  tf->max = zVecAlloc( dim );
  tf->opt = zVecAlloc( dim );
  for( i=0; i<dim; i++ ){
    w = pow( 10, zRandF(-2,2) );
    zVecSetElemNC( tf->min, i, w*zRandF(-2,-1) );
    zVecSetElemNC( tf->max, i, w*zRandF( 1, 2) );
    zVecSetElemNC( tf->opt, i, w*zRandF(-1, 1) );
  }
  test_func_reset( tf );
}

void test_func_destroy(test_func_t *tf)
{
  zVecFreeAtOnce( 3, tf->min, tf->max, tf->opt );
}

/* quadratic function, the minimum of which is 1 */
double quad_func(const zVec x, const zVec opt)
{
  int i;
  double val = 1;

  for( i=0; i<zVecSizeNC(x); i++ )
    val += (i+1) * zSqr( zVecElemNC(x,i) - zVecElemNC(opt,i) );
  return val;
}

/* quadratic function undefined in a half of the space */
double quad_nan_func(const zVec x, const zVec opt)
{
  return zVecElemNC(x,0) < zVecElemNC(opt,0) ? sqrt( -1 ) : quad_func( x, opt );
}

/* quadratic function defined only around the optimum solution, the width of which is a tenth of the range */
double quad_narrow_func(const zVec x, const zVec opt)
{
  int i;

  for( i=0; i<zVecSizeNC(x); i++ )
    if( fabs( zVecElemNC(x,i) - zVecElemNC(opt,i) ) > 0.05 ) return sqrt( -1 );
  return quad_func( x, opt );
}

/* two wells, where the narrower one centered at opt is deeper */
double two_well_func(const zVec x, const zVec opt)
{
  int i;
  double d1 = 0, d2 = 0;

  for( i=0; i<zVecSizeNC(x); i++ ){
    d1 += zSqr( zVecElemNC(x,i) - zVecElemNC(opt,i) );
    d2 += zSqr( zVecElemNC(x,i) - 1 + zVecElemNC(opt,i) );
  }
  return -3*exp( -200*d1 ) - exp( -2*d2 );
}

/* function undefined everywhere */
double nan_func(const zVec x, const zVec opt)
{
  return sqrt( -1 );
}

/* check if the answer is the best of all evaluated points. */
bool check_best(test_func_t *tf, const zVec ans, double eval)
{
  return tf->is_inside && eval == tf->best && tf->f( ans, tf->opt ) == eval;
}

/* check if the answer is close to the optimum solution relatively to the range. */
bool check_opt(test_func_t *tf, const zVec ans, double tol)
{
  int i;

  for( i=0; i<zVecSizeNC(ans); i++ )
    if( fabs( zVecElemNC(ans,i) - zVecElemNC(tf->opt,i) ) > tol * ( zVecElemNC(tf->max,i) - zVecElemNC(tf->min,i) ) ) return false;
  return true;
}

/* linear function, which is minimum at a corner of the range */
double linear_func(const zVec x, const zVec opt)
{
  int i;
  double val = 0;

  for( i=0; i<zVecSizeNC(x); i++ )
    val += zVecElemNC(opt,i) > 0 ? -zVecElemNC(x,i) : zVecElemNC(x,i);
  return val;
}

typedef int (* solver_t)(double (*)(const zVec,void*), void*, const zVec, const zVec, int, double, zVec, double*);

/* results of tests on the common specification of solvers */
typedef struct{
  bool conv, iter, null, tol, nan, size;
} test_result_t;

void test_solver(solver_t solve, test_result_t *result)
{
  test_func_t tf;
  zVec ans, ans2, wrong;
  double eval;
  int i, dim, ret, count;
  ulong seed;

  result->conv = result->iter = result->null = result->tol = result->nan = result->size = true;
  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    ans2 = zVecAlloc( dim );
    wrong = zVecAlloc( dim+1 );
    seed = zRandI( 1, 0x7fffffff-1 ); /* to reproduce the same result */
    /* convergence */
    zRandInitSeed( seed );
    ret = solve( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval );
    if( ret < 0 || !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result->conv = false;
    count = tf.count;
    /* without the evaluation value */
    test_func_reset( &tf );
    zRandInitSeed( seed );
    if( solve( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans2, NULL ) != ret ||
        !zVecMatch( ans, ans2 ) || tf.count != count ) result->null = false;
    /* termination due to the number of iterations */
    test_func_reset( &tf );
    eval = -1;
    ret = solve( test_func_eval, &tf, tf.min, tf.max, zRandI(1,8), 1.0e-6, ans, &eval );
    if( ret != -1 || !check_best( &tf, ans, eval ) ) result->iter = false;
    /* tolerance out of the available range */
    test_func_reset( &tf );
    solve( test_func_eval, &tf, tf.min, tf.max, 50, i%2 ? 0 : -1, ans, &eval );
    if( !check_best( &tf, ans, eval ) ) result->tol = false;
    test_func_reset( &tf );
    ret = solve( test_func_eval, &tf, tf.min, tf.max, 50, 2, ans, &eval );
    if( ret < 0 || !check_best( &tf, ans, eval ) ) result->tol = false;
    /* undefined values */
    tf.f = quad_nan_func;
    zVecSetElemNC( tf.opt, 0, 0.7*zVecElemNC(tf.min,0)+0.3*zVecElemNC(tf.max,0) ); /* to make the function defined at the center */
    test_func_reset( &tf );
    solve( test_func_eval, &tf, tf.min, tf.max, 50, 1.0e-6, ans, &eval );
    if( !check_best( &tf, ans, eval ) ) result->nan = false;
    tf.f = nan_func;
    test_func_reset( &tf );
    solve( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, ans, &eval );
    if( !tf.is_inside || eval != HUGE_VAL ) result->nan = false;
    /* size mismatch */
    test_func_reset( &tf );
    if( solve( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, wrong, &eval ) != -1 || tf.count != 0 ) result->size = false;
    zVecFreeAtOnce( 3, ans, ans2, wrong );
    test_func_destroy( &tf );
  }
}

/* solutions near the bounds of the range */
bool test_solver_bound(solver_t solve)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i, j, dim;
  bool result = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,3);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    for( j=0; j<dim; j++ ){
      zVecSetElemNC( tf.min, j, 0 );
      zVecSetElemNC( tf.max, j, 1 );
      zVecSetElemNC( tf.opt, j, pow( 10, zRandF(-4,-2) ) );
    }
    if( solve( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-5 ) ) result = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  return result;
}

void assert_direct(void)
{
  test_result_t result;

  test_solver( zOptSolveDIRECT, &result );
  zAssert( zOptSolveDIRECT, result.conv );
  zAssert( zOptSolveDIRECT (termination due to the number of iterations), result.iter );
  zAssert( zOptSolveDIRECT (without the evaluation value), result.null );
  zAssert( zOptSolveDIRECT (extreme tolerance), result.tol );
  zAssert( zOptSolveDIRECT (undefined values), result.nan );
  zAssert( zOptSolveDIRECT (size mismatch), result.size );
}

void assert_direct_global(void)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i;
  bool result_tol = true, result_narrow = true, result_global = true;

  tf.min = zVecCreateList( 2, 0.0, 0.0 );
  tf.max = zVecCreateList( 2, 1.0, 1.0 );
  tf.opt = zVecAlloc( 2 );
  ans = zVecAlloc( 2 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( tf.opt, zRandF(0.1,0.3), zRandF(0.1,0.3) );
    /* tolerance finer than the resolution of the function value */
    tf.f = quad_func;
    test_func_reset( &tf );
    if( zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 0, zTOL, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-6 ) ) result_tol = false;
    /* function defined only in a narrow region */
    tf.f = quad_narrow_func;
    test_func_reset( &tf );
    if( zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-2 ) ) result_narrow = false;
    /* local minimum */
    tf.f = two_well_func;
    test_func_reset( &tf );
    if( zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_global = false;
  }
  zVecFree( ans );
  test_func_destroy( &tf );
  zAssert( zOptSolveDIRECT (tolerance finer than the resolution), result_tol );
  zAssert( zOptSolveDIRECT (function defined in a narrow region), result_narrow );
  zAssert( zOptSolveDIRECT (local minimum), result_global );
}

void assert_nm(void)
{
  test_result_t result;

  test_solver( zOptSolveNM, &result );
  zAssert( zOptSolveNM, result.conv );
  zAssert( zOptSolveNM (termination due to the number of iterations), result.iter );
  zAssert( zOptSolveNM (without the evaluation value), result.null );
  zAssert( zOptSolveNM (extreme tolerance), result.tol );
  zAssert( zOptSolveNM (undefined values), result.nan );
  zAssert( zOptSolveNM (size mismatch), result.size );
}

void assert_nm_local(void)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i, j, dim;
  bool result_tol = true, result_corner = true, result_bound = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* tolerance finer than the resolution of the function value */
    if( zOptSolveNM( test_func_eval, &tf, tf.min, tf.max, 0, zTOL, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_tol = false;
    /* solution at a corner of the range */
    tf.f = linear_func;
    test_func_reset( &tf );
    if( zOptSolveNM( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_corner = false;
    for( j=0; j<dim; j++ )
      zVecSetElemNC( tf.opt, j, zVecElemNC(tf.opt,j) > 0 ? zVecElemNC(tf.max,j) : zVecElemNC(tf.min,j) );
    if( !check_opt( &tf, ans, 1.0e-3 ) ) result_corner = false;
    /* solution slightly inside of the bounds of the range */
    for( j=0; j<dim; j++ ){
      zVecSetElemNC( tf.min, j, -1 );
      zVecSetElemNC( tf.max, j,  1 );
      zVecSetElemNC( tf.opt, j, ( i+j )%2 == 0 ? 1 - pow( 10, zRandF(-2,-0.5) ) : -1 + pow( 10, zRandF(-2,-0.5) ) );
    }
    tf.f = quad_func;
    test_func_reset( &tf );
    if( zOptSolveNM( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_bound = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  zAssert( zOptSolveNM (tolerance finer than the resolution), result_tol );
  zAssert( zOptSolveNM (solution at a corner of the range), result_corner );
  zAssert( zOptSolveNM (solution near the bounds of the range), result_bound );
}

void assert_ga(void)
{
  test_result_t result;

  test_solver( zOptSolveGADefault, &result );
  zAssert( zOptSolveGA, result.conv );
  zAssert( zOptSolveGA (termination due to the number of iterations), result.iter );
  zAssert( zOptSolveGA (without the evaluation value), result.null );
  zAssert( zOptSolveGA (extreme tolerance), result.tol );
  zAssert( zOptSolveGA (undefined values), result.nan );
  zAssert( zOptSolveGA (size mismatch), result.size );
  zAssert( zOptSolveGA (solution near the bounds of the range), test_solver_bound( zOptSolveGADefault ) );
}

void assert_ga_global(void)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i, j, dim, count_miss = 0;
  bool result_tol = true, result_corner = true, result_global = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* tolerance finer than the resolution of the function value */
    if( zOptSolveGADefault( test_func_eval, &tf, tf.min, tf.max, 0, zTOL, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_tol = false;
    /* solution at a corner of the range */
    tf.f = linear_func;
    test_func_reset( &tf );
    if( zOptSolveGADefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_corner = false;
    for( j=0; j<dim; j++ )
      zVecSetElemNC( tf.opt, j, zVecElemNC(tf.opt,j) > 0 ? zVecElemNC(tf.max,j) : zVecElemNC(tf.min,j) );
    if( !check_opt( &tf, ans, 1.0e-3 ) ) result_corner = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  /* local minimum */
  tf.f = two_well_func;
  tf.min = zVecCreateList( 2, 0.0, 0.0 );
  tf.max = zVecCreateList( 2, 1.0, 1.0 );
  tf.opt = zVecAlloc( 2 );
  ans = zVecAlloc( 2 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( tf.opt, zRandF(0.1,0.3), zRandF(0.1,0.3) );
    test_func_reset( &tf );
    if( zOptSolveGADefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_global = false;
    if( !check_opt( &tf, ans, 1.0e-3 ) ) count_miss++;
  }
  if( count_miss > N/20 ) result_global = false; /* the global minimum is found not always but in most cases */
  zVecFree( ans );
  test_func_destroy( &tf );
  zAssert( zOptSolveGA (tolerance finer than the resolution), result_tol );
  zAssert( zOptSolveGA (solution at a corner of the range), result_corner );
  zAssert( zOptSolveGA (local minimum), result_global );
}

void assert_ga_population(void)
{
  zOptGA ga;
  test_func_t tf;
  zVec ans;
  double eval, prev;
  int i, j, dim, population;
  bool result_reproduce = true, result_solve = true, result_small = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* the best individual has to survive */
    zOptGACreateDefault( &ga, test_func_eval, &tf, tf.min, tf.max );
    prev = ga.eval;
    for( j=0; j<20; j++ ){
      eval = zOptGAReproduce( &ga, &tf );
      if( eval > prev || eval != ga.eval || !check_best( &tf, ga.individual[0].gene, eval ) ) result_reproduce = false;
      prev = eval;
    }
    eval = zOptGASolve( &ga, ans, &tf, 0 );
    if( !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_solve = false;
    zOptGADestroy( &ga );
    /* small population and extreme rates */
    population = zRandI(0,5);
    test_func_reset( &tf );
    if( zOptSolveGA( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, population, zRandI(0,2)*0.5, zRandI(0,2)*0.5, ans, &eval ) < 0 &&
        population < 1 ){
      if( tf.count != 0 ) result_small = false;
    } else
    if( population < 1 || !check_best( &tf, ans, eval ) ) result_small = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  zAssert( zOptGAReproduce, result_reproduce );
  zAssert( zOptGASolve, result_solve );
  zAssert( zOptSolveGA (small population), result_small );
}

void assert_pso(void)
{
  test_result_t result;

  test_solver( zOptSolvePSODefault, &result );
  zAssert( zOptSolvePSO, result.conv );
  zAssert( zOptSolvePSO (termination due to the number of iterations), result.iter );
  zAssert( zOptSolvePSO (without the evaluation value), result.null );
  zAssert( zOptSolvePSO (extreme tolerance), result.tol );
  zAssert( zOptSolvePSO (undefined values), result.nan );
  zAssert( zOptSolvePSO (size mismatch), result.size );
  zAssert( zOptSolvePSO (solution near the bounds of the range), test_solver_bound( zOptSolvePSODefault ) );
}

void assert_pso_global(void)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i, j, dim, count_miss = 0;
  bool result_tol = true, result_corner = true, result_global = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* tolerance finer than the resolution of the function value */
    if( zOptSolvePSODefault( test_func_eval, &tf, tf.min, tf.max, 0, zTOL, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_tol = false;
    /* solution at a corner of the range */
    tf.f = linear_func;
    test_func_reset( &tf );
    if( zOptSolvePSODefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_corner = false;
    for( j=0; j<dim; j++ )
      zVecSetElemNC( tf.opt, j, zVecElemNC(tf.opt,j) > 0 ? zVecElemNC(tf.max,j) : zVecElemNC(tf.min,j) );
    if( !check_opt( &tf, ans, 1.0e-3 ) ) result_corner = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  /* local minimum */
  tf.f = two_well_func;
  tf.min = zVecCreateList( 2, 0.0, 0.0 );
  tf.max = zVecCreateList( 2, 1.0, 1.0 );
  tf.opt = zVecAlloc( 2 );
  ans = zVecAlloc( 2 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( tf.opt, zRandF(0.1,0.3), zRandF(0.1,0.3) );
    test_func_reset( &tf );
    if( zOptSolvePSODefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_global = false;
    if( !check_opt( &tf, ans, 1.0e-3 ) ) count_miss++;
  }
  if( count_miss > N/20 ) result_global = false; /* the global minimum is found not always but in most cases */
  zVecFree( ans );
  test_func_destroy( &tf );
  zAssert( zOptSolvePSO (tolerance finer than the resolution), result_tol );
  zAssert( zOptSolvePSO (solution at a corner of the range), result_corner );
  zAssert( zOptSolvePSO (local minimum), result_global );
}

void assert_pso_param(void)
{
  const double coeff[] = { 0.5, 1.0, 1.5, 2.0, 2.05 };
  test_func_t tf;
  zVec ans;
  double eval;
  int i, dim, num, ret;
  bool result_coeff = true, result_num = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* various coefficients */
    if( zOptSolvePSO( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, 100, coeff[zRandI(0,4)], coeff[zRandI(0,4)], zRandF(0.1,1), ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_coeff = false;
    /* small number of particles and extreme coefficients */
    num = zRandI(0,5);
    test_func_reset( &tf );
    ret = zOptSolvePSO( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, num, zRandI(0,2)*5, zRandI(0,2)*5, zRandI(0,2), ans, &eval );
    if( num < 2 ? ( ret != -1 || tf.count != 0 ) : !check_best( &tf, ans, eval ) ) result_num = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  zAssert( zOptSolvePSO (various coefficients), result_coeff );
  zAssert( zOptSolvePSO (small number of particles), result_num );
}

void assert_cmaes(void)
{
  test_result_t result;

  test_solver( zOptSolveCMAESDefault, &result );
  zAssert( zOptSolveCMAES, result.conv );
  zAssert( zOptSolveCMAES (termination due to the number of iterations), result.iter );
  zAssert( zOptSolveCMAES (without the evaluation value), result.null );
  zAssert( zOptSolveCMAES (extreme tolerance), result.tol );
  zAssert( zOptSolveCMAES (undefined values), result.nan );
  zAssert( zOptSolveCMAES (size mismatch), result.size );
  zAssert( zOptSolveCMAES (solution near the bounds of the range), test_solver_bound( zOptSolveCMAESDefault ) );
}

void assert_cmaes_global(void)
{
  test_func_t tf;
  zVec ans;
  double eval;
  int i, j, dim, count_miss = 0;
  bool result_tol = true, result_corner = true, result_global = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    /* tolerance finer than the resolution of the function value */
    if( zOptSolveCMAESDefault( test_func_eval, &tf, tf.min, tf.max, 0, zTOL, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_tol = false;
    /* solution at a corner of the range */
    tf.f = linear_func;
    test_func_reset( &tf );
    if( zOptSolveCMAESDefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_corner = false;
    for( j=0; j<dim; j++ )
      zVecSetElemNC( tf.opt, j, zVecElemNC(tf.opt,j) > 0 ? zVecElemNC(tf.max,j) : zVecElemNC(tf.min,j) );
    if( !check_opt( &tf, ans, 1.0e-3 ) ) result_corner = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  /* local minimum */
  tf.f = two_well_func;
  tf.min = zVecCreateList( 2, 0.0, 0.0 );
  tf.max = zVecCreateList( 2, 1.0, 1.0 );
  tf.opt = zVecAlloc( 2 );
  ans = zVecAlloc( 2 );
  for( i=0; i<N; i++ ){
    zVecSetElemList( tf.opt, zRandF(0.1,0.3), zRandF(0.1,0.3) );
    test_func_reset( &tf );
    if( zOptSolveCMAESDefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) ) result_global = false;
    if( !check_opt( &tf, ans, 1.0e-3 ) ) count_miss++;
  }
  if( count_miss > N/20 ) result_global = false; /* the global minimum is found not always but in most cases */
  zVecFree( ans );
  test_func_destroy( &tf );
  zAssert( zOptSolveCMAES (tolerance finer than the resolution), result_tol );
  zAssert( zOptSolveCMAES (solution at a corner of the range), result_corner );
  zAssert( zOptSolveCMAES (local minimum), result_global );
}

/* ill-conditioned quadratic function with correlations between variables, the minimum of which is 1 */
double quad_ill_func(const zVec x, const zVec opt)
{
  int i;
  double d, sum = 0, val = 1;

  for( i=0; i<zVecSizeNC(x); i++ ){
    d = zVecElemNC(x,i) - zVecElemNC(opt,i);
    sum += d;
    val += zSqr( d );
  }
  return val + 1.0e4 * zSqr( sum );
}

void assert_cmaes_param(void)
{
  test_func_t tf;
  zVec ans;
  double eval, sigma;
  int i, j, dim, num, ret;
  bool result_ill = true, result_num = true;

  for( i=0; i<N; i++ ){
    /* ill-conditioned function */
    dim = zRandI(2,8);
    test_func_create( &tf, dim, quad_ill_func );
    ans = zVecAlloc( dim );
    for( j=0; j<dim; j++ ){
      zVecSetElemNC( tf.min, j, -1 );
      zVecSetElemNC( tf.max, j,  1 );
      zVecSetElemNC( tf.opt, j, zRandF(-0.5,0.5) );
    }
    if( zOptSolveCMAESDefault( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval ) < 0 ||
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_ill = false;
    /* small number of sample points and extreme standard deviations */
    num = zRandI(0,5);
    sigma = pow( 10, zRandF(-3,3) ) * zRandI(0,3);
    test_func_reset( &tf );
    ret = zOptSolveCMAES( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, num, sigma, ans, &eval );
    if( num < 2 || sigma == 0 ? ( ret != -1 || tf.count != 0 ) : !check_best( &tf, ans, eval ) ) result_num = false;
    zVecFree( ans );
    test_func_destroy( &tf );
  }
  zAssert( zOptSolveCMAES (ill-conditioned function), result_ill );
  zAssert( zOptSolveCMAES (small number of sample points), result_num );
}

int main(void)
{
  zRandInit();
  zEchoOff();
  assert_direct();
  assert_direct_global();
  assert_nm();
  assert_nm_local();
  assert_ga();
  assert_ga_global();
  assert_ga_population();
  assert_pso();
  assert_pso_global();
  assert_pso_param();
  assert_cmaes();
  assert_cmaes_global();
  assert_cmaes_param();
  return 0;
}
