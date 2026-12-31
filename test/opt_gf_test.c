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

void assert_direct(void)
{
  test_func_t tf;
  zVec ans, ans2, wrong;
  double eval;
  int i, dim, ret, count;
  bool result_conv = true, result_iter = true, result_null = true, result_tol = true, result_nan = true, result_size = true;

  for( i=0; i<N; i++ ){
    dim = zRandI(1,4);
    test_func_create( &tf, dim, quad_func );
    ans = zVecAlloc( dim );
    ans2 = zVecAlloc( dim );
    wrong = zVecAlloc( dim+1 );
    /* convergence */
    ret = zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans, &eval );
    if( ret < 0 || !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_conv = false;
    count = tf.count;
    /* without the evaluation value */
    test_func_reset( &tf );
    if( zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 0, 1.0e-6, ans2, NULL ) != ret ||
        !zVecMatch( ans, ans2 ) || tf.count != count ) result_null = false;
    /* termination due to the number of iterations */
    test_func_reset( &tf );
    eval = -1;
    ret = zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, zRandI(1,8), 1.0e-6, ans, &eval );
    if( ret != -1 || !check_best( &tf, ans, eval ) ) result_iter = false;
    /* tolerance out of the available range */
    test_func_reset( &tf );
    zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 50, i%2 ? 0 : -1, ans, &eval );
    if( !check_best( &tf, ans, eval ) ) result_tol = false;
    test_func_reset( &tf );
    ret = zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 50, 2, ans, &eval );
    if( ret != 0 || tf.count != 1 || !check_best( &tf, ans, eval ) ) result_tol = false;
    /* undefined values */
    tf.f = quad_nan_func;
    zVecSetElemNC( tf.opt, 0, 0 ); /* to make the function defined in a sufficiently wide region */
    test_func_reset( &tf );
    zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 50, 1.0e-6, ans, &eval );
    if( !check_best( &tf, ans, eval ) ) result_nan = false;
    tf.f = nan_func;
    test_func_reset( &tf );
    zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, ans, &eval );
    if( !tf.is_inside || eval != HUGE_VAL ) result_nan = false;
    /* size mismatch */
    test_func_reset( &tf );
    if( zOptSolveDIRECT( test_func_eval, &tf, tf.min, tf.max, 10, 1.0e-6, wrong, &eval ) != -1 || tf.count != 0 ) result_size = false;
    zVecFreeAtOnce( 3, ans, ans2, wrong );
    test_func_destroy( &tf );
  }
  zAssert( zOptSolveDIRECT, result_conv );
  zAssert( zOptSolveDIRECT (termination due to the number of iterations), result_iter );
  zAssert( zOptSolveDIRECT (without the evaluation value), result_null );
  zAssert( zOptSolveDIRECT (extreme tolerance), result_tol );
  zAssert( zOptSolveDIRECT (undefined values), result_nan );
  zAssert( zOptSolveDIRECT (size mismatch), result_size );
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
        !check_best( &tf, ans, eval ) || !check_opt( &tf, ans, 1.0e-3 ) ) result_narrow = false;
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

int main(void)
{
  zRandInit();
  zEchoOff();
  assert_direct();
  assert_direct_global();
  return 0;
}
