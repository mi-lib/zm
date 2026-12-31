/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_ga - optimization tools: genetic algorithm.
 */

#include <zm/zm_opt.h>
#include <zm/zm_rand.h>

/* extension ratio of BLX-alpha crossover */
#define ZOPT_GA_BLX_ALPHA 0.5
/* scale of distribution of REX crossover */
#define ZOPT_GA_REX_SCALE 1.3
/* width of distribution of individuals with an equal value to be regarded as converged */
#define ZOPT_GA_TOL_EQUAL 1.0e-6
/* maximum distance from the bounds to probe as a ratio to the width of the range */
#define ZOPT_GA_PROBE_DIST 0.1

/* initialize a chromosome. */
zOptGAChromosome *zOptGAChromosomeInit(zOptGAChromosome *c)
{
  c->fitness = 0;
  c->gene = NULL;
  return c;
}

/* allocate a new chromosome. */
zOptGAChromosome *zOptGAChromosomeAlloc(zOptGAChromosome *c, size_t size)
{
  if( !( c->gene = zVecAlloc( size ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  c->fitness = 0;
  return c;
}

/* free a chromosome. */
void zOptGAChromosomeFree(zOptGAChromosome *c)
{
  zVecFree( c->gene );
  c->fitness = 0;
}

/* copy a chromosome to another. */
zOptGAChromosome *zOptGAChromosomeCopy(const zOptGAChromosome *src, zOptGAChromosome *dest)
{
  zVecCopy( src->gene, dest->gene );
  dest->fitness = src->fitness;
  return dest;
}

/* randomly generate a chromosome. */
zOptGAChromosome *zOptGAChromosomeRand(zOptGAChromosome *c, const zVec min, const zVec max)
{
  zVecRand( c->gene, min, max );
  return c;
}

/* swap two chromosomes. This is utilized for quicksort of individuals. */
static void _zOptGAChromosomeSwap(zOptGAChromosome *c1, zOptGAChromosome *c2)
{
  zSwap( double, c1->fitness, c2->fitness );
  zSwap( zVec, c1->gene, c2->gene );
}

/* crossover two chromosomes based on BLX-alpha method. */
zOptGAChromosome *zOptGAChromosomeXover(const zOptGAChromosome *c1, const zOptGAChromosome *c2, const zVec min, const zVec max, zOptGAChromosome *c)
{
  int i;
  double val;

  for( i=0; i<zVecSizeNC(c->gene); i++ ){
    val = zVecElemNC(c1->gene,i)
      + zRandF( -ZOPT_GA_BLX_ALPHA, 1+ZOPT_GA_BLX_ALPHA ) * ( zVecElemNC(c2->gene,i) - zVecElemNC(c1->gene,i) );
    zVecElemNC(c->gene,i) = zLimit( val, zVecElemNC(min,i), zVecElemNC(max,i) );
  }
  return c;
}

/* zOptGA */

/* initialize a genetic population. */
void zOptGAInit(zOptGA *ga)
{
  ga->population = 0;
  ga->individual = NULL;
  ga->min = ga->max = NULL;
  ga->rate_survival = ga->rate_mutation = 0;
  ga->f = NULL;
  ga->eval = HUGE_VAL;
  ga->_index = NULL;
  ga->_weight = NULL;
}

/* create a genetic population. */
bool zOptGACreate(zOptGA *ga, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int population, double rate_survival, double rate_mutation)
{
  int i;

  zOptGAInit( ga );
  if( !zVecSizeEqual( min, max ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return false;
  }
  if( population < 1 ){
    ZRUNERROR( ZM_ERR_OPT_GA_INVALID_POPULATION, population );
    return false;
  }
  if( !( ga->individual = zAlloc( zOptGAChromosome, population ) ) ){
    ZALLOCERROR();
    return false;
  }
  ga->population = population; /* to free the individuals allocated in case of an error */
  for( i=0; i<population; i++ )
    if( !zOptGAChromosomeAlloc( &ga->individual[i], zVecSizeNC(min) ) ) goto ZOPT_GA_CREATE_ERROR;

  ga->min = zVecClone( min );
  ga->max = zVecClone( max );
  ga->_index = zIndexCreate( population );
  ga->_weight = zVecAlloc( population );
  if( !ga->min || !ga->max || !ga->_index || !ga->_weight ) goto ZOPT_GA_CREATE_ERROR;

  ga->rate_survival = rate_survival;
  ga->rate_mutation = rate_mutation;
  ga->f = f;
  zOptGARand( ga, util );
  return true;

 ZOPT_GA_CREATE_ERROR:
  ZALLOCERROR();
  zOptGADestroy( ga );
  return false;
}

/* create a genetic population with default parameters. */
bool zOptGACreateDefault(zOptGA *ga, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max)
{
  return zOptGACreate( ga, f, util, min, max, ZOPT_GA_DEFAULT_POPULATION, ZOPT_GA_RATE_SURVIVAL, ZOPT_GA_RATE_MUTATION );
}

/* destroy a genetic population. */
void zOptGADestroy(zOptGA *ga)
{
  int i;

  for( i=0; i<ga->population; i++ )
    zOptGAChromosomeFree( &ga->individual[i] );
  zFree( ga->individual );
  zVecFree( ga->min );
  zVecFree( ga->max );
  zIndexFree( ga->_index );
  zVecFree( ga->_weight );
  zOptGAInit( ga );
}

/* quick sort of population based on fitness. */
static void _zOptGAQuickSort(zOptGA *ga, int head, int tail)
{
  int i, j;
  double pivot;

  pivot = ga->individual[(head+tail)/2].fitness;
  for( i=head, j=tail; i<=j; i++, j-- ){
    while( ga->individual[i].fitness > pivot ) i++;
    while( ga->individual[j].fitness < pivot ) j--;
    if( i > j ) break;
    _zOptGAChromosomeSwap( &ga->individual[i], &ga->individual[j] );
  }
  if( j > head ) _zOptGAQuickSort( ga, head, j );
  if( i < tail ) _zOptGAQuickSort( ga, i, tail );
}

/* number of individuals that survive to the next generation. At least two are necessary as parents. */
static int _zOptGASurvivorNum(const zOptGA *ga)
{
  int num;

  num = ga->population * ga->rate_survival;
  if( num < 2 ) num = 2;
  if( num >= ga->population ) num = ga->population - 1;
  return num < 1 ? 1 : num;
}

/* compute fitnesses of individuals from a specified one to the last, and sort all individuals. */
static void _zOptGAEval(zOptGA *ga, int from, void *util)
{
  int i, j;
  double val;
  zVec gene;

  for( i=from; i<ga->population; i++ ){
    gene = ga->individual[i].gene;
    for( j=0; j<zVecSizeNC(gene); j++ ) /* to cancel rounding errors */
      zVecElemNC(gene,j) = zLimit( zVecElemNC(gene,j), zVecElemNC(ga->min,j), zVecElemNC(ga->max,j) );
    val = ga->f( gene, util );
    ga->individual[i].fitness = zIsNan( val ) ? -HUGE_VAL : -val; /* NaN is not comparable. */
  }
  _zOptGAQuickSort( ga, 0, ga->population-1 );
  ga->eval = -ga->individual[0].fitness; /* optimum value of the current population */
}

/* randomly generate individuals from a specified one to the last. */
static double _zOptGARandFrom(zOptGA *ga, int from, void *util)
{
  int i;

  for( i=from; i<ga->population; i++ )
    zOptGAChromosomeRand( &ga->individual[i], ga->min, ga->max );
  _zOptGAEval( ga, from, util );
  return ga->eval;
}

/* randomly generate a genetic population. */
double zOptGARand(zOptGA *ga, void *util)
{
  return _zOptGARandFrom( ga, 0, util );
}

/* crossover of multiple survivors based on REX, where a child is distributed around the centroid of parents. */
static void _zOptGAXoverREX(zOptGA *ga, int ns, zOptGAChromosome *c)
{
  int i, np;
  double sigma, sum = 0;

  if( ( np = zVecSizeNC(c->gene) + 1 ) > ns ) np = ns;
  sigma = np > 1 ? ZOPT_GA_REX_SCALE / sqrt( np - 1 ) : 0;
  for( i=0; i<np; i++ ){
    zIndexSwap( ga->_index, i, zRandI(i,ns-1) ); /* choose parents without duplication */
    zVecElemNC(ga->_weight,i) = zRandND( NULL, 0, sigma );
    sum += zVecElemNC(ga->_weight,i);
  }
  zVecZero( c->gene );
  for( i=0; i<np; i++ )
    zVecCatNCDRC( c->gene, zVecElemNC(ga->_weight,i) + ( 1 - sum ) / np, ga->individual[zIndexElemNC(ga->_index,i)].gene );
}

/* crossover of two survivors. */
static void _zOptGAXoverPair(zOptGA *ga, int ns, zOptGAChromosome *c)
{
  int i1, i2 = 0;

  i1 = zRandI( 0, ns-1 );
  if( ns > 1 )
    if( ( i2 = zRandI( 0, ns-2 ) ) >= i1 ) i2++;
  zOptGAChromosomeXover( &ga->individual[i1], &ga->individual[i2], ga->min, ga->max, c );
}

/* reproduce a genetic population. */
double zOptGAReproduce(zOptGA *ga, void *util)
{
  int i, ns;

  ns = _zOptGASurvivorNum( ga );
  zIndexOrder( ga->_index, 0 );
  for( i=ns; i<ga->population; i++ ){
    if( zRandF(0,1) < ga->rate_mutation )
      zOptGAChromosomeRand( &ga->individual[i], ga->min, ga->max );
    else
    if( zRandI(0,1) == 0 )
      _zOptGAXoverPair( ga, ns, &ga->individual[i] );
    else
      _zOptGAXoverREX( ga, ns, &ga->individual[i] );
  }
  _zOptGAEval( ga, ns, util );
  return ga->eval;
}

/* check if the distribution of survivors converges. If the values of them are equal except rounding errors, they
 * do not get closer to each other any more, so that the tolerance is relaxed. */
static bool _zOptGAIsConverged(const zOptGA *ga, double tol)
{
  int i, j, ns;
  double val, min, max;

  ns = _zOptGASurvivorNum( ga );
  if( ga->individual[0].fitness - ga->individual[ns-1].fitness <= zTOL * fabs( ga->individual[0].fitness ) &&
      tol < ZOPT_GA_TOL_EQUAL )
    tol = ZOPT_GA_TOL_EQUAL;
  for( i=0; i<zVecSizeNC(ga->min); i++ ){
    min = max = zVecElemNC(ga->individual[0].gene,i);
    for( j=1; j<ns; j++ ){
      val = zVecElemNC(ga->individual[j].gene,i);
      if( val < min ) min = val;
      if( val > max ) max = val;
    }
    if( max - min > tol * ( zVecElemNC(ga->max,i) - zVecElemNC(ga->min,i) ) ) return false;
  }
  return true;
}

/* probe inward from the bounds that the best individual is on, since the survivors might coincide with each other
 * on them even though the solution is inside of the range. The best individual is moved if a better point is found. */
static bool _zOptGAProbe(zOptGA *ga, void *util, double tol)
{
  int i;
  zVec gene;
  double org, min, max, width, val, d;

  if( tol < zTOL ) tol = zTOL;
  gene = ga->individual[0].gene;
  for( i=0; i<zVecSizeNC(gene); i++ ){
    org = zVecElemNC(gene,i);
    min = zVecElemNC(ga->min,i);
    max = zVecElemNC(ga->max,i);
    width = max - min;
    if( org - min > tol * width && max - org > tol * width ) continue;
    for( d=ZOPT_GA_PROBE_DIST; d>tol; d*=0.1 ){
      zVecElemNC(gene,i) = org - min < max - org ? min + d * width : max - d * width;
      val = ga->f( gene, util );
      if( val < ga->eval - zTOL * fabs( ga->eval ) ){ /* false for NaN */
        ga->individual[0].fitness = -val;
        ga->eval = val;
        return true;
      }
    }
    zVecElemNC(gene,i) = org;
  }
  return false;
}

/* reproduce generations, where all individuals except the best one are randomly regenerated when they converge,
 * until the best one is not improved any more. */
static int _zOptGATry(zOptGA *ga, void *util, int generation, double tol)
{
  int i;
  double prev = HUGE_VAL;
  bool is_first = true;

  for( i=0; i<generation; i++ ){
    if( !_zOptGAIsConverged( ga, tol ) ){
      zOptGAReproduce( ga, util );
      continue;
    }
    if( !_zOptGAProbe( ga, util, tol ) &&
        !is_first && !( ga->eval < prev - zTOL * fabs( prev ) ) ) return i; /* succeed. */
    is_first = false;
    prev = ga->eval;
    _zOptGARandFrom( ga, 1, util );
  }
  return -1;
}

/* solve an optimization problem by genetic algorithm. */
double zOptGASolve(zOptGA *ga, zVec ans, void *util, int generation)
{
  if( generation <= 0 ) generation = ZOPT_GA_DEFAULT_GENERATION;
  _zOptGATry( ga, util, generation, zTOL );
  zVecCopy( ga->individual[0].gene, ans );
  return ga->eval;
}

/* solve an optimization problem by genetic algorithm. */
int zOptSolveGA(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int population, double rate_survival, double rate_mutation, zVec ans, double *eval)
{
  zOptGA opt;
  int ret;

  if( !zVecSizeEqual( min, ans ) || !zVecSizeEqual( max, ans ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  if( !zOptGACreate( &opt, f, util, min, max, population, rate_survival, rate_mutation ) ) return -1;
  if( iter <= 0 ) iter = ZOPT_GA_DEFAULT_GENERATION;
  if( ( ret = _zOptGATry( &opt, util, iter, tol ) ) < 0 ) ZM_ITER_WARN( iter );
  zVecCopyNC( opt.individual[0].gene, ans );
  if( eval ) *eval = opt.eval;
  zOptGADestroy( &opt );
  return ret;
}

/* solve an optimization problem by genetic algorithm with default parameters. */
int zOptSolveGADefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval)
{
  return zOptSolveGA( f, util, min, max, iter, tol, ZOPT_GA_DEFAULT_POPULATION, ZOPT_GA_RATE_SURVIVAL, ZOPT_GA_RATE_MUTATION, ans, eval );
}

/* for debug */

/* print a genetic population out to a file. */
void zOptGAFPrint(FILE *fp, const zOptGA *ga)
{
  int i;

  for( i=0; i<ga->population; i++ ){
    fprintf( fp, "%g",-ga->individual[i].fitness );
    zVecValueNLFPrint( fp, ga->individual[i].gene );
  }
}
