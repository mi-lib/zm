#include <zm/zm_nle.h>

/* test problems of simultaneous nonlinear equations from
 * J. J. More, B. S. Garbow and K. E. Hillstrom, Testing Unconstrained Optimization Software,
 * ACM Transactions on Mathematical Software, 7(1), pp. 17-41, 1981.
 * the number of variables n and that of equations m are given by the sizes of vectors and matrices.
 */

/* extended Rosenbrock function (m = n, n even), solution: x_i = 1 */
zVec rosenbrock_f(const zVec var, zVec f, void *dummy)
{
  int i;
  double *x = zVecBufNC(var);

  for( i=0; i<zVecSizeNC(var); i+=2 ){
    zVecSetElemNC( f, i,   10*( x[i+1] - x[i]*x[i] ) );
    zVecSetElemNC( f, i+1, 1 - x[i] );
  }
  return f;
}

zMat rosenbrock_jac(const zVec var, zMat jac, void *dummy)
{
  int i;
  double *x = zVecBufNC(var);

  zMatZero( jac );
  for( i=0; i<zVecSizeNC(var); i+=2 ){
    zMatSetElemNC( jac, i,   i,  -20*x[i] );
    zMatSetElemNC( jac, i,   i+1, 10 );
    zMatSetElemNC( jac, i+1, i,  -1 );
  }
  return jac;
}

void rosenbrock_init(zVec var)
{
  int i;

  for( i=0; i<zVecSizeNC(var); i+=2 ){
    zVecSetElemNC( var, i,  -1.2 );
    zVecSetElemNC( var, i+1, 1.0 );
  }
}

/* extended Powell singular function (m = n, n multiple of 4), solution: x_i = 0, where the Jacobian matrix is singular */
zVec powell_f(const zVec var, zVec f, void *dummy)
{
  int i;
  double *x = zVecBufNC(var);

  for( i=0; i<zVecSizeNC(var); i+=4 ){
    zVecSetElemNC( f, i,   x[i] + 10*x[i+1] );
    zVecSetElemNC( f, i+1, sqrt(5)*( x[i+2] - x[i+3] ) );
    zVecSetElemNC( f, i+2, zSqr( x[i+1] - 2*x[i+2] ) );
    zVecSetElemNC( f, i+3, sqrt(10)*zSqr( x[i] - x[i+3] ) );
  }
  return f;
}

zMat powell_jac(const zVec var, zMat jac, void *dummy)
{
  int i;
  double *x = zVecBufNC(var);

  zMatZero( jac );
  for( i=0; i<zVecSizeNC(var); i+=4 ){
    zMatSetElemNC( jac, i,   i,    1 );
    zMatSetElemNC( jac, i,   i+1, 10 );
    zMatSetElemNC( jac, i+1, i+2, sqrt(5) );
    zMatSetElemNC( jac, i+1, i+3,-sqrt(5) );
    zMatSetElemNC( jac, i+2, i+1, 2*( x[i+1] - 2*x[i+2] ) );
    zMatSetElemNC( jac, i+2, i+2,-4*( x[i+1] - 2*x[i+2] ) );
    zMatSetElemNC( jac, i+3, i,   2*sqrt(10)*( x[i] - x[i+3] ) );
    zMatSetElemNC( jac, i+3, i+3,-2*sqrt(10)*( x[i] - x[i+3] ) );
  }
  return jac;
}

void powell_init(zVec var)
{
  int i;

  for( i=0; i<zVecSizeNC(var); i+=4 ){
    zVecSetElemNC( var, i,    3 );
    zVecSetElemNC( var, i+1, -1 );
    zVecSetElemNC( var, i+2,  0 );
    zVecSetElemNC( var, i+3,  1 );
  }
}

/* trigonometric function (m = n) */
zVec trigonometric_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), s = 0;

  for( i=0; i<n; i++ ) s += cos( x[i] );
  for( i=0; i<n; i++ )
    zVecSetElemNC( f, i, n - s + (i+1)*( 1 - cos( x[i] ) ) - sin( x[i] ) );
  return f;
}

zMat trigonometric_jac(const zVec var, zMat jac, void *dummy)
{
  int i, j, n = zVecSizeNC(var);
  double *x = zVecBufNC(var);

  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ )
      zMatSetElemNC( jac, i, j, sin( x[j] ) + ( i == j ? (i+1)*sin( x[i] ) - cos( x[i] ) : 0 ) );
  return jac;
}

void trigonometric_init(zVec var)
{
  zVecSetAll( var, 1.0/zVecSizeNC(var) );
}

/* variably dimensioned function (m = n+2), solution: x_i = 1 */
zVec variably_dimensioned_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), s = 0;

  for( i=0; i<n; i++ ){
    zVecSetElemNC( f, i, x[i] - 1 );
    s += (i+1)*( x[i] - 1 );
  }
  zVecSetElemNC( f, n,   s );
  zVecSetElemNC( f, n+1, s*s );
  return f;
}

zMat variably_dimensioned_jac(const zVec var, zMat jac, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), s = 0;

  zMatZero( jac );
  for( i=0; i<n; i++ ) s += (i+1)*( x[i] - 1 );
  for( i=0; i<n; i++ ){
    zMatSetElemNC( jac, i,   i, 1 );
    zMatSetElemNC( jac, n,   i, i+1 );
    zMatSetElemNC( jac, n+1, i, 2*s*(i+1) );
  }
  return jac;
}

void variably_dimensioned_init(zVec var)
{
  int i, n = zVecSizeNC(var);

  for( i=0; i<n; i++ ) zVecSetElemNC( var, i, 1 - (double)(i+1)/n );
}

/* Brown almost-linear function (m = n) */
zVec brown_almost_linear_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), s = 0, p = 1;

  for( i=0; i<n; i++ ){
    s += x[i];
    p *= x[i];
  }
  for( i=0; i<n-1; i++ ) zVecSetElemNC( f, i, x[i] + s - (n+1) );
  zVecSetElemNC( f, n-1, p - 1 );
  return f;
}

zMat brown_almost_linear_jac(const zVec var, zMat jac, void *dummy)
{
  int i, j, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), p;

  for( i=0; i<n-1; i++ )
    for( j=0; j<n; j++ )
      zMatSetElemNC( jac, i, j, i == j ? 2 : 1 );
  for( j=0; j<n; j++ ){
    for( p=1, i=0; i<n; i++ )
      if( i != j ) p *= x[i];
    zMatSetElemNC( jac, n-1, j, p );
  }
  return jac;
}

void brown_almost_linear_init(zVec var)
{
  zVecSetAll( var, 0.5 );
}

/* Broyden tridiagonal function (m = n) */
zVec broyden_tridiagonal_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var);

  for( i=0; i<n; i++ )
    zVecSetElemNC( f, i, ( 3 - 2*x[i] )*x[i] - ( i > 0 ? x[i-1] : 0 ) - 2*( i < n-1 ? x[i+1] : 0 ) + 1 );
  return f;
}

zMat broyden_tridiagonal_jac(const zVec var, zMat jac, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var);

  zMatZero( jac );
  for( i=0; i<n; i++ ){
    zMatSetElemNC( jac, i, i, 3 - 4*x[i] );
    if( i > 0 )   zMatSetElemNC( jac, i, i-1, -1 );
    if( i < n-1 ) zMatSetElemNC( jac, i, i+1, -2 );
  }
  return jac;
}

void broyden_tridiagonal_init(zVec var)
{
  zVecSetAll( var, -1.0 );
}

/* discrete boundary value function (m = n) */
zVec discrete_boundary_value_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), h = 1.0/(n+1);

  for( i=0; i<n; i++ )
    zVecSetElemNC( f, i, 2*x[i] - ( i > 0 ? x[i-1] : 0 ) - ( i < n-1 ? x[i+1] : 0 ) + 0.5*h*h*pow( x[i] + (i+1)*h + 1, 3 ) );
  return f;
}

zMat discrete_boundary_value_jac(const zVec var, zMat jac, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), h = 1.0/(n+1);

  zMatZero( jac );
  for( i=0; i<n; i++ ){
    zMatSetElemNC( jac, i, i, 2 + 1.5*h*h*zSqr( x[i] + (i+1)*h + 1 ) );
    if( i > 0 )   zMatSetElemNC( jac, i, i-1, -1 );
    if( i < n-1 ) zMatSetElemNC( jac, i, i+1, -1 );
  }
  return jac;
}

void discrete_boundary_value_init(zVec var)
{
  int i, n = zVecSizeNC(var);
  double t, h = 1.0/(n+1);

  for( i=0; i<n; i++ ){
    t = (i+1)*h;
    zVecSetElemNC( var, i, t*( t - 1 ) );
  }
}

/* penalty function I (m = n+1), which has no exact solution */
#define PENALTY_A 1.0e-5
zVec penalty1_f(const zVec var, zVec f, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var), s = 0;

  for( i=0; i<n; i++ ){
    zVecSetElemNC( f, i, sqrt(PENALTY_A)*( x[i] - 1 ) );
    s += x[i]*x[i];
  }
  zVecSetElemNC( f, n, s - 0.25 );
  return f;
}

zMat penalty1_jac(const zVec var, zMat jac, void *dummy)
{
  int i, n = zVecSizeNC(var);
  double *x = zVecBufNC(var);

  zMatZero( jac );
  for( i=0; i<n; i++ ){
    zMatSetElemNC( jac, i, i, sqrt(PENALTY_A) );
    zMatSetElemNC( jac, n, i, 2*x[i] );
  }
  return jac;
}

void penalty1_init(zVec var)
{
  int i;

  for( i=0; i<zVecSizeNC(var); i++ ) zVecSetElemNC( var, i, i+1 );
}

/* underdetermined systems (m < n) */
/* a point on the unit sphere (m = 1, n = 3) */
zVec sphere_f(const zVec var, zVec f, void *dummy)
{
  zVecSetElemNC( f, 0, zVecSqrNorm(var) - 1 );
  return f;
}

zMat sphere_jac(const zVec var, zMat jac, void *dummy)
{
  int i;

  for( i=0; i<zVecSizeNC(var); i++ )
    zMatSetElemNC( jac, 0, i, 2*zVecElemNC(var,i) );
  return jac;
}

void sphere_init(zVec var)
{
  zVecSetElemList( var, 2.0, 1.0, 0.5 );
}

/* a point on the intersection of two unit spheres centered at the origin and (1,0,0) (m = 2, n = 3) */
zVec two_spheres_f(const zVec var, zVec f, void *dummy)
{
  double *x = zVecBufNC(var);

  zVecSetElemNC( f, 0, x[0]*x[0] + x[1]*x[1] + x[2]*x[2] - 1 );
  zVecSetElemNC( f, 1, zSqr(x[0]-1) + x[1]*x[1] + x[2]*x[2] - 1 );
  return f;
}

zMat two_spheres_jac(const zVec var, zMat jac, void *dummy)
{
  double *x = zVecBufNC(var);

  zMatSetElemNC( jac, 0, 0, 2*x[0] );
  zMatSetElemNC( jac, 0, 1, 2*x[1] );
  zMatSetElemNC( jac, 0, 2, 2*x[2] );
  zMatSetElemNC( jac, 1, 0, 2*(x[0]-1) );
  zMatSetElemNC( jac, 1, 1, 2*x[1] );
  zMatSetElemNC( jac, 1, 2, 2*x[2] );
  return jac;
}

void two_spheres_init(zVec var)
{
  zVecSetElemList( var, 2.0, 1.0, 0.5 );
}

typedef struct{
  const char *name;
  int nv, ne;
  zVec (* f)(const zVec,zVec,void*);
  zMat (* jac)(const zVec,zMat,void*);
  void (* init)(zVec);
  bool consistent; /* true if the system has an exact solution */
} problem_t;

problem_t problem[] = {
  { "extended Rosenbrock",     10, 10, rosenbrock_f,              rosenbrock_jac,              rosenbrock_init,              true },
  { "extended Powell singular",12, 12, powell_f,                  powell_jac,                  powell_init,                  true },
  { "trigonometric",           10, 10, trigonometric_f,           trigonometric_jac,           trigonometric_init,           true },
  { "variably dimensioned",    10, 12, variably_dimensioned_f,    variably_dimensioned_jac,    variably_dimensioned_init,    true },
  { "Brown almost-linear",     10, 10, brown_almost_linear_f,     brown_almost_linear_jac,     brown_almost_linear_init,     true },
  { "Broyden tridiagonal",     10, 10, broyden_tridiagonal_f,     broyden_tridiagonal_jac,     broyden_tridiagonal_init,     true },
  { "discrete boundary value", 10, 10, discrete_boundary_value_f, discrete_boundary_value_jac, discrete_boundary_value_init, true },
  { "penalty I",               10, 11, penalty1_f,                penalty1_jac,                penalty1_init,                false },
  { "sphere",                   3,  1, sphere_f,                  sphere_jac,                  sphere_init,                  true },
  { "two spheres",              3,  2, two_spheres_f,             two_spheres_jac,             two_spheres_init,             true },
  { NULL, 0, 0, NULL, NULL, NULL, false },
};

typedef struct{
  const char *label;
  zNLE *(* assign)(zNLE*);
} method_t;

zNLE *assign_nr(zNLE *nle){ return zNLEAssignNR( nle ); }
zNLE *assign_broyden(zNLE *nle){ return zNLEAssignBroyden( nle ); }
zNLE *assign_lm_grad(zNLE *nle){ return zNLEAssignLM( nle, "grad", NULL, 0 ); }
zNLE *assign_lm_dec(zNLE *nle){ return zNLEAssignLM( nle, "dec", NULL, 0 ); }

method_t method[] = {
  { "NR",       assign_nr },
  { "Broyden",  assign_broyden },
  { "LM (grad)",assign_lm_grad },
  { "LM (dec)", assign_lm_dec },
  { NULL, NULL },
};

#define TOL_STEP zTOL
#define TOL_ERR  zTOL
#define ITER     1000

/* solve a problem by a method, and return the returned value of zNLESolve. the residual vector at the result is stored in res. */
int solve(problem_t *prob, method_t *meth, bool use_jac, zVec var, zVec res, int iter, double *err)
{
  zNLE nle;
  int ret;

  zNLECreate( &nle, prob->nv, prob->ne, prob->f, use_jac ? prob->jac : NULL );
  meth->assign( &nle );
  zEchoOff(); /* to suppress warnings of unconverged iterations */
  ret = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, iter, err );
  zEchoOn();
  zNLEDestroy( &nle );
  prob->f( var, res, NULL );
  return ret;
}

/* the success has to be reported only if the residual is small, and the residual through the last argument has to be that at the result. */
bool check_result(problem_t *prob, method_t *meth, const char *jaclabel, int ret, zVec res, double err)
{
  bool result = true;

  if( ret >= 0 && !zVecIsTol( res, TOL_ERR ) ){
    eprintf( "%s, %s (%s): succeeded with |f| = %g\n", prob->name, meth->label, jaclabel, zVecElemAbsMax(res,NULL) );
    result = false;
  }
  if( !zIsTol( err - 0.5*zVecSqrNorm(res), zTOL*( 1 + err ) ) ){
    eprintf( "%s, %s (%s): residual returned %g, actual %g\n", prob->name, meth->label, jaclabel, err, 0.5*zVecSqrNorm(res) );
    result = false;
  }
  return result;
}

/* every method has to succeed only if the residual becomes small, to solve all consistent problems,
 * and to fail for an inconsistent problem. */
void assert_nle_solve(bool use_jac)
{
  problem_t *prob;
  method_t *meth;
  zVec var, res;
  double err;
  int ret;
  bool result1 = true, result2 = true, result3 = true;
  const char *jaclabel = use_jac ? "analytic Jacobian" : "numerical Jacobian";

  for( prob=problem; prob->name; prob++ ){
    var = zVecAlloc( prob->nv );
    res = zVecAlloc( prob->ne );
    for( meth=method; meth->label; meth++ ){
      prob->init( var );
      ret = solve( prob, meth, use_jac, var, res, ITER, &err );
      if( !check_result( prob, meth, jaclabel, ret, res, err ) ) result1 = false;
      if( prob->consistent && ret < 0 ){
        eprintf( "%s, %s (%s): failed with |f| = %g\n", prob->name, meth->label, jaclabel, zVecElemAbsMax(res,NULL) );
        result2 = false;
      }
      if( !prob->consistent && ret >= 0 ){
        eprintf( "%s, %s (%s): succeeded for an inconsistent problem\n", prob->name, meth->label, jaclabel );
        result3 = false;
      }
    }
    zVecFreeAtOnce( 2, var, res );
  }
  if( use_jac ){
    zAssert( zNLESolve (success only with small residual, analytic Jacobian), result1 );
    zAssert( zNLESolve (solution of consistent problems, analytic Jacobian), result2 );
    zAssert( zNLESolve (failure for inconsistent problem, analytic Jacobian), result3 );
  } else{
    zAssert( zNLESolve (success only with small residual, numerical Jacobian), result1 );
    zAssert( zNLESolve (solution of consistent problems, numerical Jacobian), result2 );
    zAssert( zNLESolve (failure for inconsistent problem, numerical Jacobian), result3 );
  }
}

/* underdetermined systems have to be solved by every method. */
void assert_nle_underdetermined(void)
{
  problem_t *prob;
  method_t *meth;
  zVec var, res;
  double err;
  int ret;
  bool result = true;

  for( prob=problem; prob->name; prob++ ){
    if( prob->ne >= prob->nv ) continue;
    var = zVecAlloc( prob->nv );
    res = zVecAlloc( prob->ne );
    for( meth=method; meth->label; meth++ ){
      prob->init( var );
      ret = solve( prob, meth, false, var, res, ITER, &err );
      if( ret < 0 || !zVecIsTol( res, TOL_ERR ) ){
        eprintf( "%s, %s: returned %d with |f| = %g\n", prob->name, meth->label, ret, zVecElemAbsMax(res,NULL) );
        result = false;
      }
    }
    zVecFreeAtOnce( 2, var, res );
  }
  zAssert( zNLESolve (underdetermined system), result );
}

/* the analytic Jacobian matrix has to coincide with the numerical one. */
void assert_nle_jacobian(void)
{
  problem_t *prob;
  zNLE nle;
  zVec var;
  zMat jn, ja;
  bool result = true;
  const double tol = 1.0e-6;

  for( prob=problem; prob->name; prob++ ){
    var = zVecAlloc( prob->nv );
    jn = zMatAlloc( prob->ne, prob->nv );
    ja = zMatAlloc( prob->ne, prob->nv );
    zNLECreate( &nle, prob->nv, prob->ne, prob->f, NULL );
    prob->init( var );
    nle._jac( &nle, var, jn, NULL );
    prob->jac( var, ja, NULL );
    if( !zMatIsTol( zMatSubDRC( jn, ja ), tol * ( 1 + zMatElemAbsMax( ja, NULL, NULL ) ) ) ){
      eprintf( "%s: |Jn-Ja| = %g, |Ja| = %g\n", prob->name, zMatElemAbsMax( jn, NULL, NULL ), zMatElemAbsMax( ja, NULL, NULL ) );
      result = false;
    }
    zNLEDestroy( &nle );
    zMatFreeAtOnce( 2, jn, ja );
    zVecFree( var );
  }
  zAssert( zNLE (numerical Jacobian), result );
}

/* discrete boundary value function of the scaled variable y = s x, where s is given via util */
#define DBV_DIM 10
zVec discrete_boundary_value_scaled_f(const zVec var, zVec f, void *util)
{
  double s = *(double *)util;
  zVec x, ret;

  /* x is allocated instead of being assigned to a local array, since the
     destructor of zVecStruct in C++ frees the assigned array. */
  if( !( x = zVecAlloc( DBV_DIM ) ) ) return NULL;
  zVecMul( var, 1/s, x );
  ret = discrete_boundary_value_f( x, f, NULL );
  zVecFree( x );
  return ret;
}

zMat discrete_boundary_value_scaled_jac(const zVec var, zMat jac, void *util)
{
  double s = *(double *)util;
  zVec x;

  /* see discrete_boundary_value_scaled_f() for the allocation of x. */
  if( !( x = zVecAlloc( DBV_DIM ) ) ) return NULL;
  zVecMul( var, 1/s, x );
  discrete_boundary_value_jac( x, jac, NULL );
  zVecFree( x );
  return zMatDivDRC( jac, s );
}

/* the numerical Jacobian matrix has to be accurate relatively for variables of various scales, and the
 * ratio of the step has to be set by zNLESetEPSMin. */
void assert_nle_jacobian_scale(void)
{
  zNLE nle;
  zVec var;
  zMat jn, ja;
  double s, e1, e2;
  bool result1 = true, result2;
  const double tol = 1.0e-6;

  var = zVecAlloc( DBV_DIM );
  jn = zMatAlloc( DBV_DIM, DBV_DIM );
  ja = zMatAlloc( DBV_DIM, DBV_DIM );
  zNLECreate( &nle, DBV_DIM, DBV_DIM, discrete_boundary_value_scaled_f, NULL );
  for( s=1.0e-6; s<=1.0e8; s*=100 ){
    discrete_boundary_value_init( var );
    zVecMulDRC( var, s );
    nle._jac( &nle, var, jn, &s );
    discrete_boundary_value_scaled_jac( var, ja, &s );
    if( !zMatIsTol( zMatSubDRC( jn, ja ), tol * zMatElemAbsMax( ja, NULL, NULL ) ) ){
      eprintf( "scale = %g: |Jn-Ja|/|Ja| = %g\n", s, zMatElemAbsMax( jn, NULL, NULL ) / zMatElemAbsMax( ja, NULL, NULL ) );
      result1 = false;
    }
  }
  /* a larger ratio of the step causes a larger truncation error */
  s = 1.0;
  discrete_boundary_value_init( var );
  discrete_boundary_value_scaled_jac( var, ja, &s );
  nle._jac( &nle, var, jn, &s );
  e1 = zMatElemAbsMax( zMatSubDRC( jn, ja ), NULL, NULL );
  zNLESetEPSMin( &nle, 1.0e-2 );
  nle._jac( &nle, var, jn, &s );
  e2 = zMatElemAbsMax( zMatSubDRC( jn, ja ), NULL, NULL );
  if( !( result2 = e2 > 100 * e1 ) )
    eprintf( "error of numerical Jacobian: %g (default), %g (ratio = 1.0e-2)\n", e1, e2 );
  zNLEDestroy( &nle );
  zMatFreeAtOnce( 2, jn, ja );
  zVecFree( var );
  zAssert( zNLE (numerical Jacobian for variables of various scales), result1 );
  zAssert( zNLESetEPSMin, result2 );
}

/* a problem of the scaled variable y = s x */
typedef struct{
  problem_t *prob;
  double s;
  int count; /* number of evaluations */
} scaled_problem_t;

zVec scaled_f(const zVec var, zVec f, void *util)
{
  scaled_problem_t *sp = (scaled_problem_t *)util;
  zVec x, ret;

  sp->count++;
  /* see discrete_boundary_value_scaled_f() for the allocation of x. */
  if( !( x = zVecAlloc( zVecSizeNC(var) ) ) ) return NULL;
  zVecMul( var, 1/sp->s, x );
  ret = sp->prob->f( x, f, NULL );
  zVecFree( x );
  return ret;
}

/* Newton-Raphson's method, Broyden's method and Levenberg-Marquardt's method have to solve consistent problems
 * for variables of various scales, including the problem with a singular Jacobian matrix at the solution.
 * Broyden's method has to evaluate the function less than Newton-Raphson's method with the numerical
 * Jacobian matrix. */
void assert_nle_scale(void)
{
  scaled_problem_t sp;
  zNLE nle;
  zVec var, res;
  int i, ret, count[2] = { 0, 0 };
  bool result1 = true, result2 = true, result3;
  const char *label[] = { "NR", "Broyden", "LM (grad)", "LM (dec)" };

  for( sp.prob=problem; sp.prob->name; sp.prob++ ){
    if( !sp.prob->consistent ) continue;
    var = zVecAlloc( sp.prob->nv );
    res = zVecAlloc( sp.prob->ne );
    zNLECreate( &nle, sp.prob->nv, sp.prob->ne, scaled_f, NULL );
    for( i=0; i<4; i++ ){
      switch( i ){
      case 0:  zNLEAssignNR( &nle ); break;
      case 1:  zNLEAssignBroyden( &nle ); break;
      case 2:  zNLEAssignLM( &nle, "grad", NULL, 0 ); break;
      default: zNLEAssignLM( &nle, "dec", NULL, 0 );
      }
      for( sp.s=1.0e-8; sp.s<=1.0e8; sp.s*=1.0e4 ){
        sp.prob->init( var );
        zVecMulDRC( var, sp.s );
        sp.count = 0;
        zEchoOff();
        ret = zNLESolve( &nle, var, &sp, TOL_STEP, TOL_ERR, ITER, NULL );
        zEchoOn();
        if( i < 2 ) count[i] += sp.count;
        scaled_f( var, res, &sp );
        if( ret < 0 || !zVecIsTol( res, TOL_ERR ) ){
          eprintf( "%s, %s, scale = %g: returned %d with |f| = %g\n", label[i], sp.prob->name, sp.s, ret, zVecElemAbsMax(res,NULL) );
          if( i < 2 ) result1 = false; else result2 = false;
        }
      }
    }
    zNLEDestroy( &nle );
    zVecFreeAtOnce( 2, var, res );
  }
  if( !( result3 = count[1] < count[0] ) )
    eprintf( "number of evaluations: %d (NR), %d (Broyden)\n", count[0], count[1] );
  zAssert( zNLESolve (Newton-Raphson and Broyden methods for variables of various scales), result1 );
  zAssert( zNLESolve (Levenberg-Marquardt method for variables of various scales), result2 );
  zAssert( zNLESolve (less evaluations by Broyden method), result3 );
}

/* the weights on the components of the step of Newton-Raphson's method have to work for underdetermined systems. */
void assert_nle_nr_weight(void)
{
  zNLE nle;
  zVec var, res;
  bool result = true;
  const double tol = 1.0e-3;

  var = zVecAlloc( 3 );
  res = zVecAlloc( 2 );
  /* sphere: y and z are not moved */
  zNLECreate( &nle, 3, 1, sphere_f, NULL );
  zNLEAssignNR( &nle );
  zVecSetElemList( nle.wn, 1.0, 1.0e4, 1.0e4 );
  zVecSetElemList( var, 2.0, 0.5, 0.5 );
  if( zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, NULL ) < 0 ||
      !zIsTol( zVecElemNC(var,1) - 0.5, tol ) || !zIsTol( zVecElemNC(var,2) - 0.5, tol ) ){
    eprintf( "sphere: " ); zVecFPrint( stderr, var );
    result = false;
  }
  zNLEDestroy( &nle );
  /* two spheres: y is not moved */
  zNLECreate( &nle, 3, 2, two_spheres_f, NULL );
  zNLEAssignNR( &nle );
  zVecSetElemList( nle.wn, 1.0, 1.0e4, 1.0 );
  zVecSetElemList( var, 2.0, 0.5, 0.5 );
  if( zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, NULL ) < 0 ||
      !zIsTol( zVecElemNC(var,1) - 0.5, tol ) ){
    eprintf( "two spheres: " ); zVecFPrint( stderr, var );
    result = false;
  }
  zNLEDestroy( &nle );
  zVecFreeAtOnce( 2, var, res );
  zAssert( zNLESolve (weights of Newton-Raphson method for underdetermined system), result );
}

/* the coefficient of the damping of Newton-Raphson's method has to be initialized by ZM_NLE_NR_DEFAULT_DAMP_COEFF
 * and set by zNLESetNRDampCoeff. a large coefficient slows down the convergence at a singular Jacobian matrix. */
void assert_nle_nr_damp_coeff(void)
{
  problem_t *prob = &problem[1]; /* extended Powell singular function */
  zNLE nle;
  zVec var;
  int ret1, ret2;
  bool result1, result2;

  var = zVecAlloc( prob->nv );
  zNLECreate( &nle, prob->nv, prob->ne, prob->f, NULL );
  zNLEAssignNR( &nle );
  result1 = nle.nr_damp_coeff == ZM_NLE_NR_DEFAULT_DAMP_COEFF;
  prob->init( var );
  ret1 = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, NULL );
  zNLESetNRDampCoeff( &nle, 1.0e-4 );
  prob->init( var );
  zEchoOff();
  ret2 = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, NULL );
  zEchoOn();
  if( !( result2 = ret1 > 0 && ret2 == -1 ) )
    eprintf( "returned %d (default), %d (coefficient = 1.0e-4)\n", ret1, ret2 );
  zNLEDestroy( &nle );
  zVecFree( var );
  zAssert( zNLE (default coefficient of the damping of Newton-Raphson method), result1 );
  zAssert( zNLESetNRDampCoeff, result2 );
}

/* the returned value has to be 0 if the initial guess is the solution, and -1 if the number of iterations exceeds the limit. */
void assert_nle_return(void)
{
  problem_t *prob = &problem[0]; /* extended Rosenbrock function */
  method_t *meth;
  zVec var, res;
  double err;
  int ret;
  bool result1 = true, result2 = true, result3 = true;

  var = zVecAlloc( prob->nv );
  res = zVecAlloc( prob->ne );
  for( meth=method; meth->label; meth++ ){
    zVecSetAll( var, 1.0 );
    if( ( ret = solve( prob, meth, false, var, res, ITER, &err ) ) != 0 ){
      eprintf( "%s: returned %d for the initial guess at the solution\n", meth->label, ret );
      result1 = false;
    }
    prob->init( var );
    if( ( ret = solve( prob, meth, false, var, res, 2, &err ) ) != -1 ){
      eprintf( "%s: returned %d within 2 iterations\n", meth->label, ret );
      result2 = false;
    }
    prob->init( var );
    if( ( ret = solve( prob, meth, false, var, res, ITER, &err ) ) == 0 || ret > ITER ){
      eprintf( "%s: returned %d\n", meth->label, ret );
      result3 = false;
    }
  }
  zVecFreeAtOnce( 2, var, res );
  zAssert( zNLESolve (returned value for the initial guess at the solution), result1 );
  zAssert( zNLESolve (returned value for excess of iterations), result2 );
  zAssert( zNLESolve (returned number of iterations), result3 );
}

/* residual functions that cannot be evaluated somewhere, which count the number of evaluations. */
static int nan_count;

zVec nan_everywhere_f(const zVec var, zVec f, void *dummy)
{
  nan_count++;
  return zVecSetAll( f, NAN );
}

zVec nan_negative_f(const zVec var, zVec f, void *dummy)
{
  int i;

  nan_count++;
  for( i=0; i<zVecSizeNC(var); i++ )
    zVecSetElemNC( f, i, zVecElemNC(var,i) < 0 ? NAN : zSqr( zVecElemNC(var,i) ) - 1 );
  return f;
}

/* f = ( sqrt(1-|x|^2) - 1/2, x_0 - x_1 ), which is NaN for |x| > 1. at the initial guess (1,0), the residual
   is NaN on both sides along x_1, so that the numerical Jacobian matrix cannot be computed. */
zVec nan_sphere_f(const zVec var, zVec f, void *dummy)
{
  nan_count++;
  zVecSetElemNC( f, 0, sqrt( 1 - zVecSqrNorm( var ) ) - 0.5 );
  zVecSetElemNC( f, 1, zVecElemNC(var,0) - zVecElemNC(var,1) );
  return f;
}

zMat nan_jac(const zVec var, zMat jac, void *dummy)
{
  zRawVecSetAll( zMatBufNC(jac), zMatRowSizeNC(jac)*zMatColSizeNC(jac), NAN );
  return jac;
}

#define NAN_DIM 2

/* every method has to fail without falling into an infinite loop if the residual or the Jacobian matrix
 * includes NaN. */
void assert_nle_nan(void)
{
  struct{
    const char *label;
    zVec (* f)(const zVec,zVec,void*);
    zMat (* jac)(const zVec,zMat,void*);
    double x0;
  } *nc, nan_case[] = {
    { "residual NaN everywhere (analytic Jacobian)", nan_everywhere_f, nan_jac, 0 },
    { "residual NaN everywhere (numerical Jacobian)", nan_everywhere_f, NULL, 0 },
    { "analytic Jacobian NaN", nan_negative_f, nan_jac, 0 },
    { "numerical Jacobian NaN at the initial guess", nan_sphere_f, NULL, 1 },
    { NULL, NULL, NULL, 0 },
  };
  method_t *meth;
  zNLE nle;
  zVec var;
  double err;
  int ret;
  bool result = true;

  var = zVecAlloc( NAN_DIM );
  for( nc=nan_case; nc->label; nc++ )
    for( meth=method; meth->label; meth++ ){
      zNLECreate( &nle, NAN_DIM, NAN_DIM, nc->f, nc->jac );
      meth->assign( &nle );
      zVecZero( var );
      zVecSetElemNC( var, 0, nc->x0 );
      nan_count = 0;
      zEchoOff();
      ret = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, &err );
      zEchoOn();
      zNLEDestroy( &nle );
      if( ret >= 0 || nan_count > ITER * ( 2*NAN_DIM + 1 ) * 64 ){
        eprintf( "%s, %s: returned %d after %d evaluations\n", nc->label, meth->label, ret, nan_count );
        result = false;
      }
    }
  zVecFree( var );
  zAssert( zNLESolve (failure for residual or Jacobian matrix including NaN), result );
}

/* the equation of the backward Euler method for van der Pol's equation x'' - mu (1-x^2) x' + x = 0 with
 * mu = 1000 and the time step dt = 0.01, namely, f(x) = x - x_prev - dt v(x), from the state x_prev where
 * the solution of the stiff equation turns rapidly. Newton-Raphson's method moves only by an extremely
 * shortened step along a curved valley of the norm of the residual, which decreases quite slowly. */
#define SLOW_MU 1000.0
#define SLOW_DT 0.01
static const double slow_x_prev[] = { 0x1.f5fbd5813eedcp-1, -0x1.41beb14b8838ep-1 };
static int slow_count;

zVec slow_f(const zVec var, zVec f, void *dummy)
{
  double x0, x1;

  slow_count++;
  x0 = zVecElemNC(var,0);
  x1 = zVecElemNC(var,1);
  zVecSetElemNC( f, 0, x0 - slow_x_prev[0] - SLOW_DT * x1 );
  zVecSetElemNC( f, 1, x1 - slow_x_prev[1] - SLOW_DT * ( SLOW_MU*( 1 - x0*x0 )*x1 - x0 ) );
  return f;
}

zMat slow_jac(const zVec var, zMat jac, void *dummy)
{
  double x0, x1;

  x0 = zVecElemNC(var,0);
  x1 = zVecElemNC(var,1);
  zMatSetElemNC( jac, 0, 0, 1 );
  zMatSetElemNC( jac, 0, 1, -SLOW_DT );
  zMatSetElemNC( jac, 1, 0, -SLOW_DT * ( -2*SLOW_MU*x0*x1 - 1 ) );
  zMatSetElemNC( jac, 1, 1, 1 - SLOW_DT * SLOW_MU*( 1 - x0*x0 ) );
  return jac;
}

#define SLOW_ITER  10000
/* spending all the iterations takes at least SLOW_ITER evaluations of the residual. */
#define SLOW_COUNT ( SLOW_ITER / 2 )

/* Newton-Raphson's method and Broyden's method have to give up an iteration that makes little progress
 * quickly, instead of spending all the iterations, unless they succeed. */
void assert_nle_slow_progress(void)
{
  method_t *meth;
  zNLE nle;
  zVec var, res;
  zMat (* jac[])(const zVec,zMat,void*) = { slow_jac, NULL }, (** j)(const zVec,zMat,void*);
  int ret;
  bool result = true;

  var = zVecAlloc( 2 );
  res = zVecAlloc( 2 );
  for( j=jac; j<jac+2; j++ )
    for( meth=method; meth->label; meth++ ){
      if( meth->assign != assign_nr && meth->assign != assign_broyden ) continue;
      zNLECreate( &nle, 2, 2, slow_f, *j );
      meth->assign( &nle );
      zVecSetElemList( var, slow_x_prev[0], slow_x_prev[1] );
      slow_count = 0;
      zEchoOff();
      ret = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, SLOW_ITER, NULL );
      zEchoOn();
      zNLEDestroy( &nle );
      if( ret >= 0 ? !zVecIsTol( slow_f( var, res, NULL ), TOL_ERR ) : slow_count > SLOW_COUNT ){
        eprintf( "%s (%s Jacobian): returned %d after %d evaluations\n", meth->label, *j ? "analytic" : "numerical", ret, slow_count );
        result = false;
      }
    }
  zVecFreeAtOnce( 2, var, res );
  zAssert( zNLESolve (early failure without progress), result );
}

/* a smooth residual that is not finite (the value is given via util) for x_0 > 0.3 or x_1 < 0.7 */
#define bounded_is_out(v) ( zVecElemNC(v,0) > 0.3 || zVecElemNC(v,1) < 0.7 )
zVec bounded_f(const zVec var, zVec f, void *util)
{
  double x0, x1;

  if( bounded_is_out( var ) ) return zVecSetAll( f, *(double *)util );
  x0 = zVecElemNC(var,0);
  x1 = zVecElemNC(var,1);
  zVecSetElemNC( f, 0, sin( x0 ) + exp( 0.3*x1 ) );
  zVecSetElemNC( f, 1, x0*x1 + cos( x1 ) );
  return f;
}

zMat bounded_jac(const zVec var, zMat jac, void *util)
{
  double x0, x1;

  x0 = zVecElemNC(var,0);
  x1 = zVecElemNC(var,1);
  zMatSetElemNC( jac, 0, 0, cos( x0 ) );
  zMatSetElemNC( jac, 0, 1, 0.3*exp( 0.3*x1 ) );
  zMatSetElemNC( jac, 1, 0, x1 );
  zMatSetElemNC( jac, 1, 1, x0 - sin( x1 ) );
  return jac;
}

/* the numerical Jacobian matrix has to be computed by one-sided differences near the boundary of the
 * domain of the residual, and every method has to solve equations from an initial guess on the boundary. */
void assert_nle_jacobian_bounded(void)
{
  method_t *meth;
  zNLE nle;
  zVec var;
  zMat jn, ja;
  double val[] = { HUGE_VAL, -HUGE_VAL, NAN }, *v, err;
  int ret;
  bool result1 = true, result2 = true;
  const double tol = 1.0e-5;

  var = zVecCreateList( 2, 0.3-1.0e-9, 0.7+1.0e-9 );
  jn = zMatAllocSqr( 2 );
  ja = zMatAllocSqr( 2 );
  bounded_jac( var, ja, NULL );
  zNLECreate( &nle, 2, 2, bounded_f, NULL );
  for( v=val; v<val+sizeof(val)/sizeof(double); v++ ){
    nle._jac( &nle, var, jn, v );
    zMatSubDRC( jn, ja );
    if( !( zMatNorm( jn ) <= tol * zMatNorm( ja ) ) ){
      eprintf( "numerical Jacobian near the boundary for %g: relative error = %g\n", *v, zMatNorm( jn ) / zMatNorm( ja ) );
      result1 = false;
    }
  }
  zNLEDestroy( &nle );
  /* f = ( x_0^2 - 1, x_1^2 - 1 ), which is NaN for x_i < 0, from the initial guess (0,0) */
  for( meth=method; meth->label; meth++ ){
    zNLECreate( &nle, NAN_DIM, NAN_DIM, nan_negative_f, NULL );
    meth->assign( &nle );
    zVecZero( var );
    zEchoOff();
    ret = zNLESolve( &nle, var, NULL, TOL_STEP, TOL_ERR, ITER, &err );
    zEchoOn();
    zNLEDestroy( &nle );
    if( ret < 0 || !( fabs( zVecElemNC(var,0) - 1 ) < 1.0e-6 && fabs( zVecElemNC(var,1) - 1 ) < 1.0e-6 ) ){
      eprintf( "%s: returned %d, x = (%g, %g) from the boundary\n", meth->label, ret, zVecElemNC(var,0), zVecElemNC(var,1) );
      result2 = false;
    }
  }
  zVecFree( var );
  zMatFreeAtOnce( 2, jn, ja );
  zAssert( zNLE (numerical Jacobian near the boundary), result1 );
  zAssert( zNLESolve (initial guess on the boundary), result2 );
}

int main(void)
{
  assert_nle_jacobian();
  assert_nle_jacobian_scale();
  assert_nle_solve( false );
  assert_nle_solve( true );
  assert_nle_underdetermined();
  assert_nle_scale();
  assert_nle_nr_weight();
  assert_nle_nr_damp_coeff();
  assert_nle_return();
  assert_nle_nan();
  assert_nle_jacobian_bounded();
  assert_nle_slow_progress();
  return 0;
}
