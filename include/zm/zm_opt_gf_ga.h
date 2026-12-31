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
 * zOptGAChromosome defines a chromosome type for genetic algorithm.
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
 * zOptGAChromosomeXover() blends \a c1 and \a c2 in accordance with \a c2 + ratio x ( \a c1 - \a c2 ),
 * where ratio is f1 / ( f1 + f2 ) and f1 and f2 are fitnesses of \a c1 and \c2, respectively.
 * \note
 * \a rate and \a ratio should be from 0 to 1.
 */
__ZM_EXPORT zOptGAChromosome *zOptGAChromosomeXover(const zOptGAChromosome *c1, const zOptGAChromosome *c2, zOptGAChromosome *c);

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
 * \a num is the number of population.
 * \a min is the minimum pattern of gene.
 * \a max is the maximum pattern of gene.
 * \a fitness is an evaluation function to be minimized.
 * \a rate_survival is the survival rate.
 * \a rate_mutation is the mutation rate.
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
 * zOptGARand() randomly generate a genetic population \a ga. \a util is a utility pointer in computing
 * fitnesses of each individual.
 * \return
 * zOptGAReproduce() returns the fitness of the best individual in the last generation.
 */
__ZM_EXPORT double zOptGARand(zOptGA *ga, void *util);

/*! \brief reproduce a genetic population.
 *
 * zOptGAReproduce() reproduces the next generation of the genetic population \a ga. \a util is a utility
 * pointer in computing fitnesses of each individual.
 * \return
 * zOptGAReproduce() returns the fitness of the best individual in the last generation.
 */
__ZM_EXPORT double zOptGAReproduce(zOptGA *ga, void *util);

/*! \brief solve an optimization problem by genetic algorithm.
 *
 * zOptGASolve() tries to solve an optimization problem by genetic algorithm.
 * \a ga is an instance of the optimizer, which has to be created by zOptGACreate(). The answer is stored
 * to \a ans. \a util is a utility pointer to be used in computing fitnesses of each individual.
 * \a generation is the number of generation up to which the genetic population is reproduced.
 * \return
 * zOptGASolve() returns the fitness of the best individual produced by the genetic algorithm.
 */
__ZM_EXPORT double zOptGASolve(zOptGA *ga, zVec ans, void *util, int generation);

/*! \brief solve an optimization problem by genetic algorithm. */
__ZM_EXPORT int zOptSolveGA(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int population, double rate_survival, double rate_mutation, zVec ans, double *eval);

/*! \brief solve an optimization problem by genetic algorithm. */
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
