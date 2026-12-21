#include <zm/zm_ip.h>

void assert_spline_cubicequation(void)
{
  zSeq seq;
  zIP ip;
  zVec v, a, b, c, d, v_cubic;
  const int test_num = 100;
  int point_num, i, k;
  double tp[] = { 0, 2, 3, 5, 6 };
  double vp[] = { 0, 3, 1,-2, 4 };
  double t;
  bool result = true;

  point_num = sizeof(tp) / sizeof(double);
  zSeqInit( &seq );
  for( t=0, i=0; i<point_num; i++ ){
    v = zVecCreateList( 1, vp[i] );
    zSeqEnqueue( &seq, v, tp[i]-t );
    t = tp[i];
  }
  /* cubic spline interpolator */
  v = zVecAlloc( 1 );
  zVecZero( v );
  zIPCreateSpline( &ip, &seq, v, v );
  a = zVecAlloc( 1 );
  b = zVecAlloc( 1 );
  c = zVecAlloc( 1 );
  d = zVecAlloc( 1 );
  v_cubic = zVecAlloc( 1 );
  for( k=0; k<test_num; k++ ){
    i = zRandI( 0, point_num-2 );
    zIPSplineCoeff( &ip, i, a, b, c, d );
    t = zRandF( tp[i], tp[i+1] );
    zIPVec( &ip, t, v );
    t -= tp[i];
    zVecZero( v_cubic );
    zVecCatNCDRC( v_cubic, t*t*t, a );
    zVecCatNCDRC( v_cubic, t*t,   b );
    zVecCatNCDRC( v_cubic, t,     c );
    zVecAddNCDRC( v_cubic,        d );
    if( !zVecEqual( v, v_cubic, zTOL ) ){
      eprintf( "k=%d, i=%d\n", k, i );
      zVecFPrint( stderr, v );
      zVecFPrint( stderr, v_cubic );
      result = false;
    }
  }
  zVecFreeAtOnce( 6, v, a, b, c, d, v_cubic );
  zIPDestroy( &ip );
  zSeqFree( &seq );
  zAssert( zIPSplineCoeff, result );
}

/* polynomial function fitting a sequence of points sampled from a known polynomial function. */
#define TOL_PEX_IP_LSM 1.0e-10
void assert_pex_ip_lsm(void)
{
  const int dim = 4, n = 30, test_num = 100;
  zPexIP pc;
  zVec c, t, x;
  double term;
  int i, k;
  bool result = true, result_fewpoints;

  c = zVecAlloc( dim + 1 );
  t = zVecAlloc( n );
  x = zVecAlloc( n );
  for( k=0; k<test_num; k++ ){
    term = zRandF( 0.1, 10 );
    zVecRandUniform( c, -1, 1 );
    for( i=0; i<n; i++ ){
      zVecSetElemNC( t, i, zRandF( 0, term ) );
      zVecSetElemNC( x, i, zPexVal( c, zVecElemNC(t,i)/term ) );
    }
    if( !zPexIPCreateLSM( &pc, term, dim, t, x ) ){
      result = false;
      continue;
    }
    if( zVecDist( pc.c, c ) > TOL_PEX_IP_LSM * zVecNorm( c ) ) result = false;
    zPexIPFree( &pc );
  }
  /* the number of points is smaller than the number of coefficients */
  zVecSetSize( t, dim );
  zVecSetSize( x, dim );
  zEchoOff();
  result_fewpoints = !zPexIPCreateLSM( &pc, 1.0, dim, t, x );
  zEchoOn();
  zVecFreeAtOnce( 3, c, t, x );
  zAssert( zPexIPCreateLSM, result );
  zAssert( zPexIPCreateLSM (too few points), result_fewpoints );
}

/* the solution of the equality-constrained least square problem by the Lagrange multipliers, namely,
 * [ V^T V C^T; C O ] [ c; -lambda ] = [ V^T x; d ], where V is the Vandermonde matrix of the points
 * and C c = d are the boundary conditions. */
void pex_ip_boundary_lsm_kkt(double term, double *bc, const zVec t, const zVec x, zVec c)
{
  int i, j, l, m;
  zMat k;
  zVec rhs, sol, v;

  m = zVecSizeNC(c);
  k = zMatAllocSqr( m + 6 );
  rhs = zVecAlloc( m + 6 );
  sol = zVecAlloc( m + 6 );
  v = zVecAlloc( m );
  for( i=0; i<zVecSizeNC(t); i++ ){
    for( j=0; j<m; j++ ) zVecSetElemNC( v, j, pow( zVecElemNC(t,i)/term, j ) );
    for( j=0; j<m; j++ ){
      for( l=0; l<m; l++ ) zMatElemNC(k,j,l) += zVecElemNC(v,j) * zVecElemNC(v,l);
      zVecElemNC(rhs,j) += zVecElemNC(v,j) * zVecElemNC(x,i);
    }
  }
  for( j=0; j<m; j++ ){
    double cc[6];
    cc[0] = j == 0 ? 1 : 0;
    cc[1] = j == 1 ? 1/term : 0;
    cc[2] = j == 2 ? 2/zSqr(term) : 0;
    cc[3] = 1;
    cc[4] = j / term;
    cc[5] = j * ( j - 1 ) / zSqr(term);
    for( l=0; l<6; l++ ){
      zMatSetElemNC( k, m+l, j, cc[l] );
      zMatSetElemNC( k, j, m+l, cc[l] );
    }
  }
  for( l=0; l<6; l++ ) zVecSetElemNC( rhs, m+l, bc[l] );
  zLESolveGauss( k, rhs, sol );
  for( j=0; j<m; j++ ) zVecSetElemNC( c, j, zVecElemNC(sol,j) );
  zMatFree( k );
  zVecFreeAtOnce( 3, rhs, sol, v );
}

/* polynomial function that satisfies boundary conditions and fits a sequence of points. */
#define TOL_PEX_IP_BOUNDARY 1.0e-10
#define TOL_PEX_IP_BOUNDARY_LSM 1.0e-8 /* relative to the squared residual by the Lagrange multipliers */
void assert_pex_ip_boundary_lsm(void)
{
  const int dim = 8, n = 30, test_num = 100;
  zPexIP pc, pc5;
  zVec t, x, c;
  double term, bc[6], err[6], r, r_ref;
  int i, k;
  bool result_bc = true, result_lsm = true, result_dim5, result_smalldim;

  t = zVecAlloc( n );
  x = zVecAlloc( n );
  c = zVecAlloc( dim + 1 );
  for( k=0; k<test_num; k++ ){
    term = zRandF( 0.1, 10 );
    for( i=0; i<6; i++ ) bc[i] = zRandF( -1, 1 );
    for( i=0; i<n; i++ ){
      zVecSetElemNC( t, i, zRandF( 0, term ) );
      zVecSetElemNC( x, i, sin( zPIx2 * zVecElemNC(t,i) / term ) + zRandF( -0.1, 0.1 ) );
    }
    if( !zPexIPCreateBoundaryLSM( &pc, term, bc[0], bc[1], bc[2], bc[3], bc[4], bc[5], dim, t, x ) ){
      result_bc = result_lsm = false;
      continue;
    }
    /* boundary conditions, where the derivatives are evaluated with respect to t/term */
    err[0] = zPexIPVal(&pc,0) - bc[0];
    err[1] = ( zPexIPVel(&pc,0) - bc[1] ) * term;
    err[2] = ( zPexIPAcc(&pc,0) - bc[2] ) * zSqr(term);
    err[3] = zPexIPVal(&pc,term) - bc[3];
    err[4] = ( zPexIPVel(&pc,term) - bc[4] ) * term;
    err[5] = ( zPexIPAcc(&pc,term) - bc[5] ) * zSqr(term);
    if( zRawVecNorm( err, 6 ) > TOL_PEX_IP_BOUNDARY * zVecNorm( pc.c ) ) result_bc = false;
    /* comparison of the squared residual with that of the solution by the Lagrange multipliers.
     * the coefficients are not compared since the solution by the normal equation is less accurate
     * than the residual, which is stationary at the optimum. */
    pex_ip_boundary_lsm_kkt( term, bc, t, x, c );
    for( r=r_ref=0, i=0; i<n; i++ ){
      r += zSqr( zPexIPVal( &pc, zVecElemNC(t,i) ) - zVecElemNC(x,i) );
      r_ref += zSqr( zPexVal( c, zVecElemNC(t,i)/term ) - zVecElemNC(x,i) );
    }
    if( r - r_ref > TOL_PEX_IP_BOUNDARY_LSM * r_ref ) result_lsm = false;
    zPexIPFree( &pc );
  }
  /* no free coefficient */
  result_dim5 = zPexIPCreateBoundaryLSM( &pc, 2.0, 0, 1, 2, 3, 4, 5, 5, t, x ) &&
                zPexIPCreateBoundary( &pc5, 2.0, 0, 1, 2, 3, 4, 5, NULL ) && zVecEqual( pc.c, pc5.c, 0 );
  zPexIPFree( &pc );
  zPexIPFree( &pc5 );
  zEchoOff();
  result_smalldim = !zPexIPCreateBoundaryLSM( &pc, 2.0, 0, 1, 2, 3, 4, 5, 4, t, x );
  zEchoOn();
  zVecFreeAtOnce( 3, t, x, c );
  zAssert( zPexIPCreateBoundaryLSM (boundary conditions), result_bc );
  zAssert( zPexIPCreateBoundaryLSM (least square solution), result_lsm );
  zAssert( zPexIPCreateBoundaryLSM (no free coefficient), result_dim5 );
  zAssert( zPexIPCreateBoundaryLSM (too small dimension), result_smalldim );
}

/* tests of zIPVec, zIPVel, zIPAcc, zIPSecVec, zIPSecVel and zIPSecAcc of all interpolators */

#define IP_N   6
#define IP_DIM 2
#define TOL_IP 1.0e-9

enum{ IP_LINEAR, IP_LAGRANGE, IP_SPLINE_FIX, IP_SPLINE_FREE, IP_PCHIP, IP_AKIMA, IP_MAKIMA, IP_CHEBYSHEV, IP_METHOD_NUM };

static const double ip_dt[IP_N] = { 0.5, 1.0, 0.7, 1.3, 0.9, 1.1 }; /* nonuniform intervals */
static double ip_edge_vel[2][IP_DIM]; /* edge velocities for the fixed-edge spline */

static bool ip_create(zIP *ip, zSeq *seq, int method)
{
  zVec v1, v2;
  bool ret = false;

  switch( method ){
  case IP_LINEAR:      return zIPCreateLinear( ip, seq );
  case IP_LAGRANGE:    return zIPCreateLagrange( ip, seq );
  case IP_PCHIP:       return zIPCreatePCHIP( ip, seq );
  case IP_AKIMA:       return zIPCreateAkima( ip, seq );
  case IP_MAKIMA:      return zIPCreateModifiedAkima( ip, seq );
  case IP_CHEBYSHEV:   return zIPCreateChebyshev( ip, seq );
  default: ;
  }
  v1 = zVecCreateList( IP_DIM, ip_edge_vel[0][0], ip_edge_vel[0][1] );
  v2 = zVecCreateList( IP_DIM, ip_edge_vel[1][0], ip_edge_vel[1][1] );
  if( v1 && v2 )
    ret = method == IP_SPLINE_FIX ?
      zIPCreateSpline( ip, seq, v1, v2 ) :
      zIPCreateSpline( ip, seq, NULL, NULL );
  zVecFree( v1 );
  zVecFree( v2 );
  return ret;
}

/* create a sequence from values val[i][j] at the i-th point of the j-th component */
static void ip_seq_create(zSeq *seq, double val[IP_N][IP_DIM])
{
  int i;

  zSeqInit( seq );
  for( i=0; i<IP_N; i++ )
    zSeqEnqueue( seq, zVecCreateList( IP_DIM, val[i][0], val[i][1] ), ip_dt[i] );
}

/* the time of the i-th point */
static double ip_time(int i)
{
  double t = 0;
  int k;

  for( k=0; k<=i; k++ ) t += ip_dt[k];
  return t;
}

/* polynomial functions and their derivatives (order = 0, 1, 2) */
static double ip_poly(const double c[], int deg, double t, int order)
{
  double val = 0;
  int i, k;
  double term;

  for( i=order; i<=deg; i++ ){
    for( term=c[i], k=0; k<order; k++ ) term *= i - k;
    for( k=0; k<i-order; k++ ) term *= t;
    val += term;
  }
  return val;
}

/* cubic Hermite polynomial on [0,d] with end values p0, p1 and end velocities v0, v1 */
static double ip_hermite(double p0, double p1, double v0, double v1, double d, double dt, int order)
{
  double s, dp;

  s = dt / d;
  dp = p1 - p0;
  switch( order ){
  case 0: return p0 + dp*s*s*(3-2*s) + v0*dt*(1-s)*(1-s) + v1*dt*s*(s-1);
  case 1: return dp*6*s*(1-s)/d + v0*(1-4*s+3*s*s) + v1*s*(3*s-2);
  case 2: return dp*6*(1-2*s)/(d*d) + v0*(6*s-4)/d + v1*(6*s-2)/d;
  default: ;
  }
  return 0;
}

/* check if the interpolator ip is evaluated at time t to be val, vel and acc for each component */
static bool ip_check_at(zIP *ip, double t, double val[IP_DIM], double vel[IP_DIM], double acc[IP_DIM])
{
  zVec v;
  int j;
  bool ret = true;

  v = zVecAlloc( IP_DIM );
  zIPVec( ip, t, v );
  for( j=0; j<IP_DIM; j++ ) if( !zIsTol( zVecElem(v,j) - val[j], TOL_IP ) ) ret = false;
  zIPVel( ip, t, v );
  for( j=0; j<IP_DIM; j++ ) if( !zIsTol( zVecElem(v,j) - vel[j], TOL_IP ) ) ret = false;
  zIPAcc( ip, t, v );
  for( j=0; j<IP_DIM; j++ ) if( !zIsTol( zVecElem(v,j) - acc[j], TOL_IP ) ) ret = false;
  zVecFree( v );
  return ret;
}

/* check if the interpolator ip reproduces polynomial functions with coefficients c[j][] */
static bool ip_check_poly(zIP *ip, double c[IP_DIM][IP_N], int deg)
{
  double t, val[IP_DIM], vel[IP_DIM], acc[IP_DIM];
  zVec v, a;
  int i, j, k;
  bool ret = true;

  for( k=0; k<=100; k++ ){
    t = ip_time(0) + ( ip_time(IP_N-1) - ip_time(0) ) * k / 100;
    for( j=0; j<IP_DIM; j++ ){
      val[j] = ip_poly( c[j], deg, t, 0 );
      vel[j] = ip_poly( c[j], deg, t, 1 );
      acc[j] = ip_poly( c[j], deg, t, 2 );
    }
    if( !ip_check_at( ip, t, val, vel, acc ) ) ret = false;
  }
  v = zVecAlloc( IP_DIM );
  a = zVecAlloc( IP_DIM );
  for( i=0; i<IP_N; i++ ){
    t = ip_time(i);
    zIPSecVel( ip, i, v );
    zIPSecAcc( ip, i, a );
    for( j=0; j<IP_DIM; j++ ){
      if( !zIsTol( zIPSecVal(ip,i,j) - ip_poly( c[j], deg, t, 0 ), TOL_IP ) ||
          !zIsTol( zVecElem(v,j) - ip_poly( c[j], deg, t, 1 ), TOL_IP ) ||
          !zIsTol( zVecElem(a,j) - ip_poly( c[j], deg, t, 2 ), TOL_IP ) ) ret = false;
    }
  }
  zVecFree( v );
  zVecFree( a );
  return ret;
}

/* check if a piecewise cubic interpolator ip is the Hermite polynomial determined by the values and
 * the velocities at sections on each segment, and if the acceleration at each section is that of the
 * adjacent segment at the end, or the average of those of the both segments at an intermediate point.
 * If c2 is true, the continuity of the acceleration is also checked. */
static bool ip_check_hermite(zIP *ip, bool c2)
{
  zVec v0, v1, a;
  double d, dt, val[IP_DIM], vel[IP_DIM], acc[IP_DIM], al, ar, ae;
  int i, j, k;
  bool ret = true;

  v0 = zVecAlloc( IP_DIM );
  v1 = zVecAlloc( IP_DIM );
  a = zVecAlloc( IP_DIM );
  for( i=0; i<IP_N-1; i++ ){
    zIPSecVel( ip, i, v0 );
    zIPSecVel( ip, i+1, v1 );
    d = ip_dt[i+1];
    for( k=0; k<10; k++ ){
      dt = zRandF( 0, d );
      for( j=0; j<IP_DIM; j++ ){
        val[j] = ip_hermite( zIPSecVal(ip,i,j), zIPSecVal(ip,i+1,j), zVecElem(v0,j), zVecElem(v1,j), d, dt, 0 );
        vel[j] = ip_hermite( zIPSecVal(ip,i,j), zIPSecVal(ip,i+1,j), zVecElem(v0,j), zVecElem(v1,j), d, dt, 1 );
        acc[j] = ip_hermite( zIPSecVal(ip,i,j), zIPSecVal(ip,i+1,j), zVecElem(v0,j), zVecElem(v1,j), d, dt, 2 );
      }
      if( !ip_check_at( ip, ip_time(i)+dt, val, vel, acc ) ) ret = false;
    }
  }
  for( i=0; i<IP_N; i++ ){
    zIPSecAcc( ip, i, a );
    for( j=0; j<IP_DIM; j++ ){
      al = ar = 0;
      if( i > 0 ){ /* acceleration at the end of the preceding segment */
        zIPSecVel( ip, i-1, v0 );
        zIPSecVel( ip, i, v1 );
        al = ip_hermite( zIPSecVal(ip,i-1,j), zIPSecVal(ip,i,j), zVecElem(v0,j), zVecElem(v1,j), ip_dt[i], ip_dt[i], 2 );
      }
      if( i < IP_N-1 ){ /* acceleration at the beginning of the following segment */
        zIPSecVel( ip, i, v0 );
        zIPSecVel( ip, i+1, v1 );
        ar = ip_hermite( zIPSecVal(ip,i,j), zIPSecVal(ip,i+1,j), zVecElem(v0,j), zVecElem(v1,j), ip_dt[i+1], 0, 2 );
      }
      ae = i == 0 ? ar : ( i == IP_N-1 ? al : 0.5 * ( al + ar ) );
      if( !zIsTol( zVecElem(a,j) - ae, TOL_IP ) ) ret = false;
      if( c2 && i > 0 && i < IP_N-1 && !zIsTol( al - ar, TOL_IP ) ) ret = false;
    }
  }
  zVecFreeAtOnce( 3, v0, v1, a );
  return ret;
}

/* check if the interpolator ip interpolates the given points by zIPVec and zIPSecVec */
static bool ip_check_points(zIP *ip, double val[IP_N][IP_DIM])
{
  zVec v;
  int i, j;
  bool ret = true;

  v = zVecAlloc( IP_DIM );
  for( i=0; i<IP_N; i++ ){
    zIPVec( ip, ip_time(i), v );
    for( j=0; j<IP_DIM; j++ )
      if( !zIsTol( zVecElem(v,j) - val[i][j], TOL_IP ) ||
          !zIsTol( zVecElem(zIPSecVec(ip,i),j) - val[i][j], TOL_IP ) ) ret = false;
  }
  zVecFree( v );
  return ret;
}

/* slopes of Akima's interpolation (modified = false) and the modified Akima interpolation */
static void ip_akima_slope(double val[IP_N][IP_DIM], int j, bool modified, double slope[IP_N])
{
  double m[IP_N+3], w1, w2;
  int i;

  for( i=0; i<IP_N-1; i++ )
    m[i+2] = ( val[i+1][j] - val[i][j] ) / ip_dt[i+1];
  m[1] = 2*m[2] - m[3];
  m[0] = 2*m[1] - m[2];
  m[IP_N+1] = 2*m[IP_N] - m[IP_N-1];
  m[IP_N+2] = 2*m[IP_N+1] - m[IP_N];
  for( i=0; i<IP_N; i++ ){
    w1 = fabs( m[i+3] - m[i+2] );
    w2 = fabs( m[i+1] - m[i] );
    if( modified ){
      w1 += 0.5 * fabs( m[i+3] + m[i+2] );
      w2 += 0.5 * fabs( m[i+1] + m[i] );
    }
    slope[i] = w1 + w2 == 0 ? 0.5 * ( m[i+1] + m[i+2] ) : ( w1 * m[i+1] + w2 * m[i+2] ) / ( w1 + w2 );
  }
}

/* check method-specific properties for random points */
static bool ip_check_method(zIP *ip, int method, double val[IP_N][IP_DIM])
{
  zVec v, a;
  double slope[IP_N], s, sp, t;
  int i, j, k;
  bool ret = true;

  v = zVecAlloc( IP_DIM );
  a = zVecAlloc( IP_DIM );
  switch( method ){
  case IP_LINEAR: /* segmented lines */
    for( i=0; i<IP_N; i++ ){
      zIPSecVel( ip, i, v );
      zIPSecAcc( ip, i, a );
      for( j=0; j<IP_DIM; j++ ){
        s  = i < IP_N-1 ? ( val[i+1][j] - val[i][j] ) / ip_dt[i+1] : ( val[i][j] - val[i-1][j] ) / ip_dt[i];
        sp = i > 0 ? ( val[i][j] - val[i-1][j] ) / ip_dt[i] : 0;
        if( !zIsTol( zVecElem(v,j) - s, TOL_IP ) ) ret = false;
        if( i == 0 || i == IP_N-1 ){
          if( zVecElem(a,j) != 0 ) ret = false;
        } else
        if( zVecElem(a,j) != ( s > sp ? HUGE_VAL : ( s < sp ? -HUGE_VAL : 0 ) ) ) ret = false;
      }
      /* zIPAcc at (or within a relative tolerance from) the section */
      for( k=-1; k<=1; k++ ){
        zIPAcc( ip, ip_time(i) + k*0.1*zTOL*( ip_time(IP_N-1) - ip_time(0) ), v );
        for( j=0; j<IP_DIM; j++ ) /* exact comparison since they can be infinite */
          if( zVecElem(v,j) != zVecElem(a,j) ) ret = false;
      }
      if( i == IP_N-1 ) break;
      for( k=0; k<10; k++ ){
        t = zRandF( 0, ip_dt[i+1] );
        zIPVec( ip, ip_time(i)+t, v );
        zIPVel( ip, ip_time(i)+t, a );
        for( j=0; j<IP_DIM; j++ ){
          s = ( val[i+1][j] - val[i][j] ) / ip_dt[i+1];
          if( !zIsTol( zVecElem(v,j) - ( val[i][j] + s*t ), TOL_IP ) ||
              !zIsTol( zVecElem(a,j) - s, TOL_IP ) ) ret = false;
        }
        zIPAcc( ip, ip_time(i)+t, v );
        if( !zVecIsTol( v, TOL_IP ) ) ret = false;
      }
    }
    break;
  case IP_SPLINE_FIX: /* velocities at the both ends */
    zIPSecVel( ip, 0, v );
    zIPSecVel( ip, IP_N-1, a );
    for( j=0; j<IP_DIM; j++ )
      if( !zIsTol( zVecElem(v,j) - ip_edge_vel[0][j], TOL_IP ) ||
          !zIsTol( zVecElem(a,j) - ip_edge_vel[1][j], TOL_IP ) ) ret = false;
    break;
  case IP_SPLINE_FREE: /* zero accelerations at the both ends */
    zIPSecAcc( ip, 0, v );
    zIPSecAcc( ip, IP_N-1, a );
    if( !zVecIsTol( v, TOL_IP ) || !zVecIsTol( a, TOL_IP ) ) ret = false;
    break;
  case IP_AKIMA:
  case IP_MAKIMA: /* slopes given by H. Akima (1970) and its modified version */
    for( j=0; j<IP_DIM; j++ ){
      ip_akima_slope( val, j, method == IP_MAKIMA, slope );
      for( i=0; i<IP_N; i++ ){
        zIPSecVel( ip, i, v );
        if( !zIsTol( zVecElem(v,j) - slope[i], TOL_IP ) ) ret = false;
      }
    }
    break;
  default: ;
  }
  zVecFree( v );
  zVecFree( a );
  return ret;
}

void assert_ip_methods(void)
{
  const char *name[] = { "linear", "Lagrange", "spline (fixed edges)", "spline (free edges)", "PCHIP", "Akima", "modified Akima", "Chebyshev" };
  /* the maximum degree of polynomials reproduced by each method */
  const int deg[] = { 1, IP_N-1, 3, 1, 1, 1, 1, IP_N-1 };
  double val[IP_N][IP_DIM], c[IP_DIM][IP_N], t, prev[IP_DIM];
  zSeq seq;
  zIP ip;
  zVec v;
  int method, i, j, k;
  bool result_poly = true, result_points = true, result_hermite = true, result_method = true, result_monotone = true;

  for( method=0; method<IP_METHOD_NUM; method++ ){
    /* reproduction of polynomial functions */
    for( j=0; j<IP_DIM; j++ )
      for( i=0; i<IP_N; i++ ) c[j][i] = i <= deg[method] ? zRandF(-2,2) : 0;
    for( i=0; i<IP_N; i++ )
      for( j=0; j<IP_DIM; j++ ) val[i][j] = ip_poly( c[j], deg[method], ip_time(i), 0 );
    for( j=0; j<IP_DIM; j++ ){
      ip_edge_vel[0][j] = ip_poly( c[j], deg[method], ip_time(0), 1 );
      ip_edge_vel[1][j] = ip_poly( c[j], deg[method], ip_time(IP_N-1), 1 );
    }
    ip_seq_create( &seq, val );
    if( !ip_create( &ip, &seq, method ) || !ip_check_poly( &ip, c, deg[method] ) ){
      eprintf( "polynomial reproduction failed: %s\n", name[method] );
      result_poly = false;
    }
    zIPDestroy( &ip );
    zSeqFree( &seq );
    /* random points */
    for( i=0; i<IP_N; i++ )
      for( j=0; j<IP_DIM; j++ ) val[i][j] = zRandF(-5,5);
    for( j=0; j<IP_DIM; j++ ){
      ip_edge_vel[0][j] = zRandF(-5,5);
      ip_edge_vel[1][j] = zRandF(-5,5);
    }
    ip_seq_create( &seq, val );
    if( !ip_create( &ip, &seq, method ) ){
      eprintf( "creation failed: %s\n", name[method] );
      result_points = false;
      zSeqFree( &seq );
      continue;
    }
    if( !ip_check_points( &ip, val ) ){
      eprintf( "interpolation failed: %s\n", name[method] );
      result_points = false;
    }
    if( method >= IP_SPLINE_FIX && method <= IP_MAKIMA && !ip_check_hermite( &ip, method <= IP_SPLINE_FREE ) ){
      eprintf( "Hermite polynomial check failed: %s\n", name[method] );
      result_hermite = false;
    }
    if( !ip_check_method( &ip, method, val ) ){
      eprintf( "method-specific check failed: %s\n", name[method] );
      result_method = false;
    }
    zIPDestroy( &ip );
    zSeqFree( &seq );
  }
  /* Lagrange and Chebyshev interpolations find the same polynomial */
  {
    zIP ip2;
    zVec v2;

    for( i=0; i<IP_N; i++ )
      for( j=0; j<IP_DIM; j++ ) val[i][j] = zRandF(-5,5);
    ip_seq_create( &seq, val );
    v = zVecAlloc( IP_DIM );
    v2 = zVecAlloc( IP_DIM );
    if( ip_create( &ip, &seq, IP_LAGRANGE ) && ip_create( &ip2, &seq, IP_CHEBYSHEV ) ){
      for( k=0; k<=100; k++ ){
        t = ip_time(0) + ( ip_time(IP_N-1) - ip_time(0) ) * k / 100;
        zIPVec( &ip, t, v ); zIPVec( &ip2, t, v2 );
        if( !zVecEqual( v, v2, TOL_IP ) ) result_method = false;
        zIPVel( &ip, t, v ); zIPVel( &ip2, t, v2 );
        if( !zVecEqual( v, v2, TOL_IP ) ) result_method = false;
        zIPAcc( &ip, t, v ); zIPAcc( &ip2, t, v2 );
        if( !zVecEqual( v, v2, TOL_IP ) ) result_method = false;
      }
      zIPDestroy( &ip2 );
    } else
      result_method = false;
    zIPDestroy( &ip );
    zSeqFree( &seq );
    zVecFree( v2 );
    zVecFree( v );
  }
  /* PCHIP preserves monotonicity */
  for( j=0; j<IP_DIM; j++ ) val[0][j] = zRandF(-5,5);
  for( i=1; i<IP_N; i++ )
    for( j=0; j<IP_DIM; j++ ) /* the first component is increasing and the second is decreasing */
      val[i][j] = val[i-1][j] + ( j == 0 ? 1 : -1 ) * ( zRandI(0,1) ? zRandF(0,5) : 0 );
  ip_seq_create( &seq, val );
  v = zVecAlloc( IP_DIM );
  if( ip_create( &ip, &seq, IP_PCHIP ) ){
    for( j=0; j<IP_DIM; j++ ) prev[j] = val[0][j];
    for( k=0; k<=1000; k++ ){
      zIPVec( &ip, ip_time(0) + ( ip_time(IP_N-1) - ip_time(0) ) * k / 1000, v );
      if( zVecElem(v,0) < prev[0] - TOL_IP || zVecElem(v,1) > prev[1] + TOL_IP ) result_monotone = false;
      for( j=0; j<IP_DIM; j++ ) prev[j] = zVecElem(v,j);
    }
  } else
    result_monotone = false;
  zIPDestroy( &ip );
  zSeqFree( &seq );
  zVecFree( v );

  zAssert( zIPCreate* (reproduction of polynomials), result_poly );
  zAssert( zIPVec and zIPSecVec (interpolation of points), result_points );
  zAssert( zIPVec/Vel/Acc and zIPSecVel/Acc (piecewise cubic Hermite polynomials), result_hermite );
  zAssert( zIPCreate* (method-specific properties), result_method );
  zAssert( zIPCreatePCHIP (monotonicity), result_monotone );
}

/* tests of zIPQueryAssign and zIPCreate */

static double ip_seq_create_rand(zSeq *seq, int n, int dim)
{
  int i, j;
  zVec v;
  double dt, t = 0;

  zSeqInit( seq );
  for( i=0; i<n; i++ ){
    v = zVecAlloc( dim );
    for( j=0; j<dim; j++ ) zVecSetElemNC( v, j, zRandF(-1,1) );
    t += ( dt = i == 0 ? 0 : zRandF(0.5,1.5) );
    zSeqEnqueue( seq, v, dt );
  }
  return t;
}

static bool ip_match(zIP *ip1, zIP *ip2, double tmax)
{
  zVec v1, v2;
  double t;
  bool ret = true;

  v1 = zVecAlloc( zVecSizeNC(zIPSecVec(ip1,0)) );
  v2 = zVecAlloc( zVecSizeNC(zIPSecVec(ip1,0)) );
  for( t=0; t<=tmax; t+=0.05 ){
    zIPVec( ip1, t, v1 ); zIPVec( ip2, t, v2 );
    if( !zVecEqual( v1, v2, zTOL ) ) ret = false;
    zIPVel( ip1, t, v1 ); zIPVel( ip2, t, v2 );
    if( !zVecEqual( v1, v2, zTOL ) ) ret = false;
  }
  zVecFree( v1 );
  zVecFree( v2 );
  return ret;
}

void assert_ip_query_assign(void)
{
  const char *typestr[] = { "linear", "lagrange", "chebyshev", "spline", "pchip", "akima", "modified_akima" };
  zSeq seq;
  zIP ip1, ip2;
  zVec v1, v2, v;
  double tmax;
  int i;
  bool result = true, ret;

  tmax = ip_seq_create_rand( &seq, 6, 2 );
  for( i=0; i<7; i++ ){
    zIPInit( &ip1 );
    if( !zIPQueryAssign( &ip1, typestr[i] ) || strcmp( ip1.com->typestr, typestr[i] ) != 0 || !zIPCreate( &ip1, &seq ) ){
      result = false;
      continue;
    }
    switch( i ){
    case 0: ret = zIPCreateLinear( &ip2, &seq ); break;
    case 1: ret = zIPCreateLagrange( &ip2, &seq ); break;
    case 2: ret = zIPCreateChebyshev( &ip2, &seq ); break;
    case 3: ret = zIPCreateSpline( &ip2, &seq, NULL, NULL ); break;
    case 4: ret = zIPCreatePCHIP( &ip2, &seq ); break;
    case 5: ret = zIPCreateAkima( &ip2, &seq ); break;
    default: ret = zIPCreateModifiedAkima( &ip2, &seq );
    }
    if( !ret || ip1.com != ip2.com || !ip_match( &ip1, &ip2, tmax ) ) result = false;
    zIPDestroy( &ip1 );
    if( !zIPCreate( &ip1, &seq ) || !ip_match( &ip1, &ip2, tmax ) ) result = false; /* create again */
    zIPDestroy( &ip1 );
    zIPDestroy( &ip2 );
  }
  zAssert( zIPQueryAssign + zIPCreate, result );

  zIPInit( &ip1 );
  zEchoOff();
  result = !zIPCreate( &ip1, &seq ) && !zIPQueryAssign( &ip1, "unknown" ) && !ip1.com && !zIPCreate( &ip1, &seq );
  zEchoOn();
  zAssert( zIPQueryAssign + zIPCreate (invalid cases), result );

  result = zIPQueryCreate( &ip1, &seq, "pchip" ) == &ip1 && zIPCreatePCHIP( &ip2, &seq ) && ip_match( &ip1, &ip2, tmax );
  zIPDestroy( &ip1 );
  zIPDestroy( &ip2 );
  zEchoOff();
  result = result && !zIPQueryCreate( &ip1, &seq, "unknown" ) && !ip1.com;
  zEchoOn();
  zAssert( zIPQueryCreate, result );

  v1 = zVecCreateList( 2, 0.3, -0.2 );
  v2 = zVecCreateList( 2, -0.1, 0.4 );
  v = zVecAlloc( 2 );
  result = zIPCreateSpline( &ip1, &seq, v1, NULL ) &&
           zVecEqual( zIPVel( &ip1, 0, v ), v1, zTOL ) && zVecIsTol( zIPAcc( &ip1, tmax, v ), zTOL ) &&
           !zVecIsTol( zIPAcc( &ip1, 0, v ), zTOL );
  zIPDestroy( &ip1 );
  result = result && zIPCreateSpline( &ip1, &seq, NULL, v2 ) &&
           zVecIsTol( zIPAcc( &ip1, 0, v ), zTOL ) && zVecEqual( zIPVel( &ip1, tmax, v ), v2, zTOL );
  zIPDestroy( &ip1 );
  result = result && zIPCreateSpline( &ip1, &seq, v1, v2 ) &&
           zVecEqual( zIPVel( &ip1, 0, v ), v1, zTOL ) && zVecEqual( zIPVel( &ip1, tmax, v ), v2, zTOL );
  zIPDestroy( &ip1 );
  zVecFree( v1 );
  v1 = zVecCreateList( 3, 0.3, -0.2, 0.1 );
  zEchoOff();
  result = result && !zIPCreateSpline( &ip1, &seq, v1, NULL ) && !zIPCreateSpline( &ip1, &seq, NULL, v1 );
  zEchoOn();
  zAssert( zIPCreateSpline (edge conditions), result );
  zVecFreeAtOnce( 3, v1, v2, v );
  zSeqFree( &seq );
}

int main(void)
{
  zRandInit();
  assert_spline_cubicequation();
  assert_ip_methods();
  assert_ip_query_assign();
  assert_pex_ip_lsm();
  assert_pex_ip_boundary_lsm();
  return 0;
}
