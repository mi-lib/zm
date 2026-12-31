/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_ga - optimization tools: genetic algorithm.
 */

#ifndef __ZM_OPT_GF_GA_H__
#define __ZM_OPT_GF_GA_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zOptGAChromosome
 * \brief chromosome class for GA
 *
 * zOptGAChromosome defines a chromosome type for genetic algorithm. The larger fitness is the better.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zOptGAChromosome ){
  double fitness;
  zVec gene;
};

__BEGIN_DECLS

/*! \brief initialize a chromosome.
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeInit(zOptGAChromosome *c);

/*! \brief allocate a chromosome.
 *
 * zOptGAChromosomeAlloc() allocates a chromosome \a c with a \a size gene = double-precision
 * floating-point vector.
 * \return
 * zOptGAChromosomeAlloc() returns a pointer to the newly allocated chromosome.
 * \sa
 * zOptGAChromosomeFree
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeAlloc(zOptGAChromosome *c, size_t size);

/*! \brief free a chromosome.
 *
 * zOptGAChromosomeFree() frees gene of a chromosome \a c.
 */
__ZM_EXPORT void zOptGAChromosomeFree(zOptGAChromosome *c);

/*! \brief copy a chromosome.
 *
 * zOptGAChromosomeCopy() copies a chromosome \a src to another \a dest.
 * \return
 * zOptGAChromosomeCopy() returns a pointer to \a dest.
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeCopy(const zOptGAChromosome *src, zOptGAChromosome *dest);

/*! \brief randomly generate a chromosome.
 *
 * zOptGAChromosomeRand() generates a chromosome \a c randomly within the range between the minimum
 * pattern \a min and the maximum \a max.
 * \return
 * zOptGAChromosomeRand() returns a pointer \a c.
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeRand(zOptGAChromosome *c, const zVec min, const zVec max);

/*! \brief crossover two chromosomes.
 *
 * zOptGAChromosomeXover() generates a chromosome \a c from \a c1 and \a c2 based on BLX-alpha method.
 * Each component of \a c is randomly chosen from the interval between those of \a c1 and \a c2 extended
 * by half of its length on both sides, and is limited within the range from \a min to \a max.
 * \return
 * zOptGAChromosomeXover() returns a pointer \a c.
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeXover(const zOptGAChromosome *c1, const zOptGAChromosome *c2, const zVec min, const zVec max, zOptGAChromosome *c);

__END_DECLS

/* default parameters of genetic algorithm */
#define ZOPT_GA_DEFAULT_GENERATION 1000
#define ZOPT_GA_DEFAULT_POPULATION  100
#define ZOPT_GA_RATE_SURVIVAL         0.3
#define ZOPT_GA_RATE_MUTATION         0.05

/*! \struct zOptGA
 * \brief GA solver class
 *
 * In C++, zOptGA(f, util, min, max, population, rate_survival, rate_mutation) creates a genetic
 * population (see zOptGACreate()), and the destructor destroys it. It throws std::invalid_argument if
 * \a f, \a min or \a max is the null pointer, the sizes of \a min and \a max differ, or \a population is
 * not positive, and std::bad_alloc if it fails to allocate memory. A genetic population can be neither
 * copied nor moved. The methods return the same with the corresponding functions, where create()
 * destroys the previous population in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zOptGA ){
  int population;
  zOptGAChromosome *individual;
  zVec min;
  zVec max;
  double rate_survival;
  double rate_mutation;
  double (* f)(zVec,void*);
  double eval;
  zIndex _index; /* internal workspace to choose parents */
  zVec _weight;  /* internal workspace for weights on parents */
#ifdef __cplusplus
  zOptGA();
  zOptGA(double (* _f)(const zVec,void*), void *util, const zVec _min, const zVec _max, int _population=ZOPT_GA_DEFAULT_POPULATION, double _rate_survival=ZOPT_GA_RATE_SURVIVAL, double _rate_mutation=ZOPT_GA_RATE_MUTATION);
  zOptGA(const zOptGA &) = delete;
  zOptGA &operator=(const zOptGA &) = delete;
  ~zOptGA();
  bool create(double (* _f)(const zVec,void*), void *util, const zVec _min, const zVec _max, int _population=ZOPT_GA_DEFAULT_POPULATION, double _rate_survival=ZOPT_GA_RATE_SURVIVAL, double _rate_mutation=ZOPT_GA_RATE_MUTATION);
  void destroy();
  double rand(void *util);
  double reproduce(void *util);
  double solve(zVec ans, void *util, int generation=ZOPT_GA_DEFAULT_GENERATION);
  void fprint(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

__ZM_EXPORT void zOptGAInit(zOptGA *ga);

/*! \brief create a genetic population.
 *
 * zOptGACreate() creates a new genetic population \a ga.
 * \a population is the number of individuals.
 * \a min is the minimum pattern of gene.
 * \a max is the maximum pattern of gene.
 * \a f is an evaluation function to be minimized. An individual for which \a f returns NaN is regarded as
 * the worst. \a util is a utility pointer to be passed to \a f.
 * \a rate_survival is the ratio of individuals that survive to the next generation in order of the evaluation
 * value. The other individuals are replaced with children of the survivors.
 * \a rate_mutation is the ratio of children that are randomly generated.
 * \return
 * zOptGACreate() returns the true value if succeed, or the false value otherwise.
 */
__ZM_EXPORT bool zOptGACreate(zOptGA *ga, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int population, double rate_survival, double rate_mutation);

/*! \brief create a genetic population with default parameters. */
__ZM_EXPORT bool zOptGACreateDefault(zOptGA *ga, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max);

/*! \brief destroy a genetic population.
 *
 * zOptGADestroy() destroys a genetic population \a ga.
 */
__ZM_EXPORT void zOptGADestroy(zOptGA *ga);

/*! \brief randomly generate a genetic population.
 *
 * zOptGARand() randomly generates a genetic population \a ga. \a util is a utility pointer to be passed to the
 * evaluation function.
 * \return
 * zOptGARand() returns the evaluation value of the best individual.
 */
__ZM_EXPORT double zOptGARand(zOptGA *ga, void *util);

/*! \brief reproduce a genetic population.
 *
 * zOptGAReproduce() reproduces the next generation of the genetic population \a ga. \a util is a utility
 * pointer to be passed to the evaluation function.
 * \return
 * zOptGAReproduce() returns the evaluation value of the best individual in the new generation.
 */
__ZM_EXPORT double zOptGAReproduce(zOptGA *ga, void *util);

/*! \brief solve an optimization problem by genetic algorithm.
 *
 * zOptGASolve() tries to solve an optimization problem by genetic algorithm.
 * \a ga is an instance of the optimizer, which has to be created by zOptGACreate(). The answer is stored
 * to \a ans. \a util is a utility pointer to be passed to the evaluation function.
 * \a generation is the maximum number of generations up to which the genetic population is reproduced. When it
 * is not positive, ZOPT_GA_DEFAULT_GENERATION is adopted instead. It terminates earlier if the population
 * converges.
 * \return
 * zOptGASolve() returns the evaluation value of the best individual produced by the genetic algorithm.
 */
__ZM_EXPORT double zOptGASolve(zOptGA *ga, zVec ans, void *util, int generation);

/*! \brief solve an optimization problem by genetic algorithm.
 *
 * zOptSolveGA() solves an optimization problem by a real-coded genetic algorithm.
 * \a f is a function to be minimized within the range from \a min to \a max. \a util is a utility pointer
 * to be passed to \a f. \a f is never evaluated out of the range. A point where \a f returns NaN is
 * regarded as the worst.
 * \a iter is the maximum number of generations. When it is not positive, ZOPT_GA_DEFAULT_GENERATION is
 * adopted instead.
 * \a tol is the tolerance of the solution as a ratio to the width of the range.
 * See zOptGACreate() for \a population, \a rate_survival and \a rate_mutation.
 * The best of all evaluated points and the value at that point are stored in \a ans and \a eval,
 * respectively, even if it does not converge. \a eval can be the null pointer.
 *
 * zOptSolveGADefault() uses the default parameters.
 * \return
 * zOptSolveGA() and zOptSolveGADefault() return the number of generations if it converges. They return -1 if
 *  - it does not converge within \a iter generations
 *  - the sizes of \a min, \a max and \a ans do not coincide
 *  - \a population is not positive
 *  - it fails to allocate internal working memory
 * \notes
 * The solution might be a local minimum even if it converges.
 * They do not initialize the random number generator. Call zRandInit() in advance if necessary.
 */
__ZM_EXPORT int zOptSolveGA(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int population, double rate_survival, double rate_mutation, zVec ans, double *eval);

/*! \brief solve an optimization problem by genetic algorithm with default parameters. */
__ZM_EXPORT int zOptSolveGADefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval);

/*! \brief print a genetic population out to a file.
 */
__ZM_EXPORT void zOptGAFPrint(FILE *fp, const zOptGA *ga);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline int solveGA(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int population, double rate_survival, double rate_mutation, zVec ans, double *eval){ return zOptSolveGA( f, util, min, max, iter, tol, population, rate_survival, rate_mutation, ans, eval ); }
inline int solveGA(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval){ return zOptSolveGADefault( f, util, min, max, iter, tol, ans, eval ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#ifdef __cplusplus
/* C++ methods */
inline zOptGA::zOptGA(double (* _f)(const zVec,void*), void *util, const zVec _min, const zVec _max, int _population, double _rate_survival, double _rate_mutation) : zOptGA(){
  if( !_f ) throw std::invalid_argument( "zOptGA: no evaluation function" );
  if( !_min || !_max || !zVecSizeEqual( _min, _max ) ) throw std::invalid_argument( "zOptGA: invalid bounds" );
  if( _population < 1 ) throw std::invalid_argument( "zOptGA: invalid population" );
  if( !zOptGACreate( this, _f, util, _min, _max, _population, _rate_survival, _rate_mutation ) ) throw std::bad_alloc();
}
inline zOptGA::zOptGA(){ zOptGAInit( this ); }
inline zOptGA::~zOptGA(){ zOptGADestroy( this ); }
inline bool zOptGA::create(double (* _f)(const zVec,void*), void *util, const zVec _min, const zVec _max, int _population, double _rate_survival, double _rate_mutation){
  zOptGADestroy( this );
  return zOptGACreate( this, _f, util, _min, _max, _population, _rate_survival, _rate_mutation );
}
inline void zOptGA::destroy(){ zOptGADestroy( this ); }
inline double zOptGA::rand(void *util){ return zOptGARand( this, util ); }
inline double zOptGA::reproduce(void *util){ return zOptGAReproduce( this, util ); }
inline double zOptGA::solve(zVec ans, void *util, int generation){ return zOptGASolve( this, ans, util, generation ); }
inline void zOptGA::fprint(FILE *fp) const { zOptGAFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_OPT_GF_GA_H__ */
