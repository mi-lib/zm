#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <zm/zm_opt.h>
#include <time.h>

typedef struct{
  char *name;
  double (* testfunc)(zVec,void*);
  void (* create_boundary_answer)(zVec*,zVec*,zVec*,double*);
} sample_t;

#define TESTFUNC( name )         testfunc_##name
#define BOUNDARY_ANSWER( name )  create_boundary_answer_##name
#define SAMPLE( name )           sample_##name
#define SAMPLE_DEF( name ) sample_t SAMPLE( name ) = { #name, TESTFUNC( name ), BOUNDARY_ANSWER( name ) }

/* Ackley function */
double TESTFUNC( ackley )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 20-20*exp(-0.2*sqrt((zSqr(x1)+zSqr(x2))/2))-exp((cos(zPIx2*x1)+cos(zPIx2*x2))/2);
}
void BOUNDARY_ANSWER( ackley )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-33.0,-33.0 );
  *max = zVecCreateList( 2, 33.0, 33.0 );
  *ans = zVecCreateList( 2,  0.0,  0.0 );
  *val_ans = -zE;
}
SAMPLE_DEF( ackley );

/* Rosenbrock function */
double TESTFUNC( rosenbrock )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 100 * zSqr(x2-x1*x1) + zSqr(x1-1);
}
void BOUNDARY_ANSWER( rosenbrock )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-5.0,-5.0 );
  *max = zVecCreateList( 2, 5.0, 5.0 );
  *ans = zVecCreateList( 2, 1.0, 1.0 );
  *val_ans = 0;
}
SAMPLE_DEF( rosenbrock );

/* Beale function */
double TESTFUNC( beale )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return zSqr(1.5-x1+x1*x2) + zSqr(2.25-x1+x1*x2*x2) + zSqr(2.625-x1+x1*x2*x2*x2);
}
void BOUNDARY_ANSWER( beale )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-4.5,-4.5 );
  *max = zVecCreateList( 2, 4.5, 4.5 );
  *ans = zVecCreateList( 2, 3.0, 0.5 );
  *val_ans = 0;
}
SAMPLE_DEF( beale );

/* Goldstein & Price function */
double TESTFUNC( gp )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return ( 1 + zSqr(x1+x2+1) * (19-14*x1+3*x1*x1-14*x2+6*x1*x2+3*x2*x2) )
       * ( 30 + zSqr(2*x1-3*x2) * (18-32*x1+12*x1*x1+48*x2-36*x1*x2+27*x2*x2) );
}
void BOUNDARY_ANSWER( gp )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-2.0,-2.0 );
  *max = zVecCreateList( 2, 2.0, 2.0 );
  *ans = zVecCreateList( 2, 0.0,-1.0 );
  *val_ans = 3.0;
}
SAMPLE_DEF( gp );

/* Booth function */
double TESTFUNC( booth )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return zSqr(x1+2*x2-7) + zSqr(2*x1+x2-5);
}
void BOUNDARY_ANSWER( booth )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-10.0,-10.0 );
  *max = zVecCreateList( 2, 10.0, 10.0 );
  *ans = zVecCreateList( 2, 1.0, 3.0 );
  *val_ans = 0;
}
SAMPLE_DEF( booth );

/* Bukin function No. 6 */
double TESTFUNC( bukin6 )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 100 * sqrt(fabs(x2-0.01*x1*x1)) + 0.01 * fabs(x1+10);
}
void BOUNDARY_ANSWER( bukin6 )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-15.0,-3.0 );
  *max = zVecCreateList( 2, -5.0, 3.0 );
  *ans = zVecCreateList( 2,-10.0, 1.0 );
  *val_ans = 0;
}
SAMPLE_DEF( bukin6 );

/* Matyas function */
double TESTFUNC( matyas )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 0.26*(x1*x1+x2*x2) -0.48*x1*x2;
}
void BOUNDARY_ANSWER( matyas )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-10.0,-10.0 );
  *max = zVecCreateList( 2, 10.0, 10.0 );
  *ans = zVecCreateList( 2, 0.0, 0.0 );
  *val_ans = 0;
}
SAMPLE_DEF( matyas );

/* Levi function No. 13 */
double TESTFUNC( levi13 )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return zSqr(sin(zPI*3*x1)) + zSqr(x1-1)*(1+zSqr(sin(zPI*3*x2))) + zSqr(x2-1)*(1+zSqr(sin(zPIx2*x2)));
}
void BOUNDARY_ANSWER( levi13 )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-10.0,-10.0 );
  *max = zVecCreateList( 2, 10.0, 10.0 );
  *ans = zVecCreateList( 2, 1.0, 1.0 );
  *val_ans = 0;
}
SAMPLE_DEF( levi13 );

/* three-hump camel function */
double TESTFUNC( thcamel )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 2*x1*x1 - 1.05*pow(x1,4) + pow(x1,6)/6 + x1*x2 + x2*x2;
}
void BOUNDARY_ANSWER( thcamel )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-5.0,-5.0 );
  *max = zVecCreateList( 2, 5.0, 5.0 );
  *ans = zVecCreateList( 2, 0.0, 0.0 );
  *val_ans = 0;
}
SAMPLE_DEF( thcamel );

/* Easom function */
double TESTFUNC( easom )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return -cos(x1)*cos(x2)*exp(-(zSqr(x1-zPI)+zSqr(x2-zPI)));
}
void BOUNDARY_ANSWER( easom )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-100.0,-100.0 );
  *max = zVecCreateList( 2, 100.0, 100.0 );
  *ans = zVecCreateList( 2, zPI, zPI );
  *val_ans = -1;
}
SAMPLE_DEF( easom );

/* eggholder function */
double TESTFUNC( eggholder )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return -(x2+47)*sin(sqrt(fabs(x2+0.5*x1+47))) - x1*sin(sqrt(fabs(x1-x2-47)));
}
void BOUNDARY_ANSWER( eggholder )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-512.0,-512.0 );
  *max = zVecCreateList( 2, 512.0, 512.0 );
  *ans = zVecCreateList( 2, 512.0, 404.2319 );
  *val_ans = -959.640662720851;
}
SAMPLE_DEF( eggholder );

/* McCormick function */
double TESTFUNC( mccormick )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return sin(x1+x2) + zSqr(x1-x2) - 1.5*x1 + 2.5*x2;
}
void BOUNDARY_ANSWER( mccormick )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-1.5,-3.0 );
  *max = zVecCreateList( 2, 4.0, 4.0 );
  *ans = zVecCreateList( 2, 0.5-zPI/3,-0.5-zPI/3 );
  *val_ans = -sqrt(3)/2 - zPI/3 - 1;
}
SAMPLE_DEF( mccormick );

/* Styblinski-Tang function */
double TESTFUNC( st )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return 0.5 * ( pow(x1,4)-16*x1*x1+5*x1 + pow(x2,4)-16*x2*x2+5*x2 );
}
void BOUNDARY_ANSWER( st )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-5.0,-3.0 );
  *max = zVecCreateList( 2, 4.0, 4.0 );
  *ans = zVecCreateList( 2,-2.903534,-2.903534 );
  *val_ans = -78.3323314075428;
}
SAMPLE_DEF( st );

/* Gaussian mixture model */
double TESTFUNC( gmm )(zVec x, void *dummy)
{
  double x1, x2;

  x1 = zVecElem(x,0);
  x2 = zVecElem(x,1);
  return   -exp(-0.3*(zSqr(x1-5)+zSqr(x2-7)))
         -5*exp(-2.0*(zSqr(x1+4)+zSqr(x2+5)))
         -2*exp(-0.5*(zSqr(x1-5)+zSqr(x2+8)))
         -3*exp(-0.3*(zSqr(x1+6)+zSqr(x2-6)));
}
void BOUNDARY_ANSWER( gmm )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  *min = zVecCreateList( 2,-10.0,-10.0 );
  *max = zVecCreateList( 2, 10.0, 10.0 );
  *ans = zVecCreateList( 2, -4.0, -5.0 );
  *val_ans = -5.0;
}
SAMPLE_DEF( gmm );

/* n-dimensional Rosenbrock function */
double TESTFUNC( rosenbrock_nd )(zVec x, void *dummy)
{
  int i;
  double val = 0;

  for( i=1; i<zVecSize(x); i++ )
    val += 100 * zSqr( zVecElem(x,i) - zSqr(zVecElem(x,i-1)) ) + zSqr( zVecElem(x,i-1) - 1 );
  return val;
}
void create_boundary_answer_nd(int dim, double min_val, double max_val, double ans_val, zVec *min, zVec *max, zVec *ans)
{
  zVecSetAll( ( *min = zVecAlloc( dim ) ), min_val );
  zVecSetAll( ( *max = zVecAlloc( dim ) ), max_val );
  zVecSetAll( ( *ans = zVecAlloc( dim ) ), ans_val );
}
void BOUNDARY_ANSWER( rosenbrock5 )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  create_boundary_answer_nd( 5, -5.0, 5.0, 1.0, min, max, ans );
  *val_ans = 0;
}
sample_t SAMPLE( rosenbrock5 ) = { "rosenbrock5", TESTFUNC( rosenbrock_nd ), BOUNDARY_ANSWER( rosenbrock5 ) };
void BOUNDARY_ANSWER( rosenbrock10 )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  create_boundary_answer_nd( 10, -5.0, 5.0, 1.0, min, max, ans );
  *val_ans = 0;
}
sample_t SAMPLE( rosenbrock10 ) = { "rosenbrock10", TESTFUNC( rosenbrock_nd ), BOUNDARY_ANSWER( rosenbrock10 ) };

/* 5-dimensional Rastrigin function */
double TESTFUNC( rastrigin5 )(zVec x, void *dummy)
{
  int i;
  double val = 0;

  for( i=0; i<zVecSize(x); i++ )
    val += zSqr(zVecElem(x,i)) + 10 * ( 1 - cos(zPIx2*zVecElem(x,i)) );
  return val;
}
void BOUNDARY_ANSWER( rastrigin5 )(zVec *min, zVec *max, zVec *ans, double *val_ans)
{
  create_boundary_answer_nd( 5, -5.12, 5.12, 0, min, max, ans );
  *val_ans = 0;
}
SAMPLE_DEF( rastrigin5 );

sample_t *sample[] = {
  &SAMPLE( ackley ),     /* Ackley */
  &SAMPLE( rosenbrock ), /* Rosenbrock */
  &SAMPLE( beale ),      /* Beale */
  &SAMPLE( gp ),         /* Goldstein & Price */
  &SAMPLE( booth ),      /* Booth */
  &SAMPLE( bukin6 ),     /* Bukin No. 6 */
  &SAMPLE( matyas ),     /* Matyas */
  &SAMPLE( levi13 ),     /* Levi No. 13 */
  &SAMPLE( thcamel ),    /* three-hump camel */
  &SAMPLE( easom ),      /* Easom */
  &SAMPLE( eggholder ),  /* Eggholder */
  &SAMPLE( mccormick ),  /* McCormick */
  &SAMPLE( st ),         /* Styblinski-Tang */
  &SAMPLE( gmm ),        /* mixed Gaussian */
  &SAMPLE( rosenbrock5 ),  /* 5-dimensional Rosenbrock */
  &SAMPLE( rosenbrock10 ), /* 10-dimensional Rosenbrock */
  &SAMPLE( rastrigin5 ),   /* 5-dimensional Rastrigin */
  NULL,
};

typedef struct{
  char *name;
  int (* solve)(double (*)(const zVec,void*), void*, const zVec, const zVec, int, double, zVec, double*);
} method_t;

method_t method[] = {
  { "DIRECT", zOptSolveDIRECT },
  { "Nelder-Mead", zOptSolveNM },
  { "GA", zOptSolveGADefault },
  { "PSO", zOptSolvePSODefault },
  { "CMA-ES", zOptSolveCMAESDefault },
  { NULL, NULL },
};

#define TRIAL      20     /* default number of trials */
#define TOL        1.0e-8 /* tolerance given to the solvers */
#define TOL_VAL    1.0e-6 /* tolerance of the function value to judge success */
#define RATE_SHIFT 0.3    /* maximum displacement of bounds */

/* function to be tested with a counter of evaluations */
typedef struct{
  double (* testfunc)(zVec,void*);
  long count;
} counter_t;

double count_eval(const zVec x, void *util)
{
  counter_t *counter = (counter_t *)util;

  counter->count++;
  return counter->testfunc( x, NULL );
}

/* randomly narrow the range, keeping the answer in it, so that the answer is not at a special position such as
 * the center of the range. */
void shift_range(const zVec min, const zVec max, const zVec ans, zVec min_shifted, zVec max_shifted)
{
  int i;

  for( i=0; i<zVecSize(ans); i++ ){
    zVecSetElem( min_shifted, i, zVecElem(min,i) + zRandF(0,RATE_SHIFT) * ( zVecElem(ans,i) - zVecElem(min,i) ) );
    zVecSetElem( max_shifted, i, zVecElem(max,i) - zRandF(0,RATE_SHIFT) * ( zVecElem(max,i) - zVecElem(ans,i) ) );
  }
}

double timespec2msec(struct timespec *tp1, struct timespec *tp2)
{
  return ( tp2->tv_sec - tp1->tv_sec ) * 1.0e3 + ( tp2->tv_nsec - tp1->tv_nsec ) * 1.0e-6;
}

#ifdef __WINDOWS__
# ifndef CLOCK_PROCESS_CPUTIME_ID
#  define CLOCK_PROCESS_CPUTIME_ID 0
# endif /* CLOCK_PROCESS_CPUTIME_ID */
int clock_gettime(int dummy, struct timespec* spec)
{
  /* get system clock (nsno sec order) as FILETIME type since 1stJan1601 */
  __int64 wintime;
  GetSystemTimeAsFileTime((FILETIME*)&wintime);
  wintime -= 116444736000000000i64; /* since 1stJan1601 to 1stJan1970 */
  spec->tv_sec = wintime / 10000000i64; /* seconds */
  spec->tv_nsec = wintime % 10000000i64 * 100; /* nano - seconds */
  return 0;
};
#endif

/* apply a method to a problem with various ranges. */
void benchmark(method_t *method, sample_t *sample, zVec min[], zVec max[], double val_ans, int trial)
{
  zVec var, err;
  counter_t counter;
  struct timespec tp1, tp2;
  double val, msec = 0;
  int i, count_success = 0, count_converge = 0;

  var = zVecAlloc( zVecSize(min[0]) );
  err = zVecAlloc( trial );
  counter.testfunc = sample->testfunc;
  counter.count = 0;
  for( i=0; i<trial; i++ ){
    clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &tp1 );
    if( method->solve( count_eval, &counter, min[i], max[i], 0, TOL, var, &val ) >= 0 ) count_converge++;
    clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &tp2 );
    msec += timespec2msec( &tp1, &tp2 );
    zVecSetElem( err, i, val - val_ans );
    if( val - val_ans < TOL_VAL * zMax( 1, fabs(val_ans) ) ) count_success++;
  }
  printf( " %-12s %7.1f %8.1f %11.1f %10.3f %12.3e\n", method->name,
    100.0*count_success/trial, 100.0*count_converge/trial, (double)counter.count/trial, msec/trial,
    zDataMedian( zVecBuf(err), trial ) );
  zVecFree( var );
  zVecFree( err );
}

/* usage: opt_benchmark_test [number of trials] */
int main(int argc, char *argv[])
{
  zVec min, max, ans, *min_shifted, *max_shifted;
  double val_ans;
  sample_t **sp;
  method_t *mp;
  int i, trial;

  if( argc < 2 || ( trial = atoi( argv[1] ) ) <= 0 ) trial = TRIAL;
  min_shifted = zAlloc( zVec, trial );
  max_shifted = zAlloc( zVec, trial );
  if( !min_shifted || !max_shifted ) return EXIT_FAILURE;
  zRandInit();
  zEchoOff(); /* to suppress warnings in cases where the solvers do not converge */
  printf( "%d trials for each problem\n", trial );
  printf( " %-12s %7s %8s %11s %10s %12s\n", "method", "success", "converge", "evaluation", "time", "error" );
  printf( " %-12s %7s %8s %11s %10s %12s\n", "", "[%]", "[%]", "(mean)", "(mean)[ms]", "(median)" );
  for( sp=sample; *sp; sp++ ){
    (*sp)->create_boundary_answer( &min, &max, &ans, &val_ans );
    for( i=0; i<trial; i++ ){
      min_shifted[i] = zVecAlloc( zVecSize(min) );
      max_shifted[i] = zVecAlloc( zVecSize(max) );
      shift_range( min, max, ans, min_shifted[i], max_shifted[i] );
    }
    printf( "[%s] minimum=%.10g at ", (*sp)->name, val_ans );
    zVecPrint( ans );
    for( mp=method; mp->name; mp++ )
      benchmark( mp, *sp, min_shifted, max_shifted, val_ans, trial );
    for( i=0; i<trial; i++ )
      zVecFreeAtOnce( 2, min_shifted[i], max_shifted[i] );
    zVecFreeAtOnce( 3, min, max, ans );
  }
  free( min_shifted );
  free( max_shifted );
  return 0;
}
