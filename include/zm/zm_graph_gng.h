/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_graph_gng.h
 * \brief Growing Neural Gas.
 * \author Zhidao
 */

#ifndef __ZM_GRAPH_GNG_H__
#define __ZM_GRAPH_GNG_H__

#include <zm/zm_vec_data.h>

__BEGIN_DECLS

/* ********************************************************** */
/*! \defgroup GNG
 * \{ *//* ************************************************** */

/*! \brief data of a unit: a reference vector and an accumulated error. */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNGUnitData ){
  zVec v;
  double error;
};

/*! \brief data of an edge: the age. */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNGEdgeData ){
  int age;
};

/*! \struct zGNGUnit
 * \brief unit (node) and edge of Growing Neural Gas, which are classes of an undirected graph.
 */
ZEDA_DEF_GRAPH_CLASS( zGNGUnit, zGNGEdge, zGNGUnitData, zGNGEdgeData );

#define ZM_GNG_DEFAULT_BATCH_TRIAL_SIZE         100
#define ZM_GNG_DEFAULT_LIFETIME                  50
#define ZM_GNG_DEFAULT_EXTENTION_COEFF_CLOSEST    0.2
#define ZM_GNG_DEFAULT_EXTENTION_COEFF_NEIGHBOR   0.006
#define ZM_GNG_DEFAULT_REDUCTION_RATIO1           0.5
#define ZM_GNG_DEFAULT_REDUCTION_RATIO2           0.995

/*! \brief Growing Neural Gas class.
 *
 * The network is an undirected graph \a graph of units of zGNGUnit and edges of zGNGEdge, which can be
 * iterated by zGraphForEachNode( &gng->graph, zGNGUnit, unit ) and zGraphForEachEdge( &gng->graph, zGNGEdge, edge ).
 *
 * The original paper about the algorithm is:
 * Bernd Fritzke, A Growing Neural Gas Network Learns Topologies, in Advances in Neural Information
 * Processing Systems 7, G. Tesauro, D. S. Touretzky and T. K. Leen (eds.), MIT Press, pp. 625-632, 1995.
 *
 * In C++, zGNG(dim, f, util) initializes a Growing Neural Gas of \a dim-dimensional vectors (see
 * zGNGInit()), and the destructor destroys it. It throws std::invalid_argument if \a dim is not
 * positive, and std::bad_alloc if it fails to allocate memory. A Growing Neural Gas can be neither
 * copied nor moved. The methods return the same with the corresponding functions and macros, where
 * init() destroys the previous one in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNG ){
  zGraph graph;
  int batch_trial_size;
  int lifetime;
  double extention_coeff_closest;
  double extention_coeff_neighbor;
  double error_reduction_ratio1;
  double error_reduction_ratio2;
  zVec (* sampler)(zVec,void*);
  zVec _v;
#ifdef __cplusplus
  zGNG();
  zGNG(int dim, zVec (* f)(zVec,void*)=NULL, void *util=NULL);
  zGNG(const zGNG &) = delete;
  zGNG &operator=(const zGNG &) = delete;
  ~zGNG();
  zGNG *init(int dim, zVec (* f)(zVec,void*)=NULL, void *util=NULL);
  void destroy();
  bool update(void *util);
  int unitNum() const;
  int edgeNum() const;
  void setBatchTrialSize(int s);
  void setLifetime(int lt);
  void setExtentionCoeffClosest(double e);
  void setExtentionCoeffNeighbor(double e);
  void setErrorReductionRatio1(double r);
  void setErrorReductionRatio2(double r);
  void setSampler(zVec (* s)(zVec,void*));
  void fprint(FILE *fp=stdout) const;
  void fwrite(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

/*! \brief numbers of units and edges of Growing Neural Gas. */
#define zGNGUnitNum(gng) zGraphNodeNum( &(gng)->graph )
#define zGNGEdgeNum(gng) zGraphEdgeNum( &(gng)->graph )

#define zGNGSetBatchTrialSize(gng,s)         ( (gng)->batch_trial_size = (s) )
#define zGNGSetLifetime(gng,lt)              ( (gng)->lifetime = (lt) )
#define zGNGSetExtentionCoeffClosest(gng,e)  ( (gng)->extention_coeff_closest = (e) )
#define zGNGSetExtentionCoeffNeighbor(gng,e) ( (gng)->extention_coeff_neighbor = (e) )
#define zGNGSetErrorReductionRatio1(gng,r)   ( (gng)->error_reduction_ratio1 = (r) )
#define zGNGSetErrorReductionRatio2(gng,r)   ( (gng)->error_reduction_ratio2 = (r) )
#define zGNGSetSampler(gng,s)                ( (gng)->sampler = (s) )

/*! \brief initialize Growing Neural Gas.
 *
 * zGNGInit() initializes a Growing Neural Gas \a gng of \a dim-dimensional vectors, and creates the
 * first two units at different samples. \a f is the sampler, which puts a sample into the given vector
 * with a utility pointer \a util and returns it, or returns the null pointer if it fails. The same
 * \a util has to be given to zGNGUpdate(). If \a f is the null pointer, the default sampler is used,
 * which randomly selects a vector of a set of vectors given as a pointer to zVecData by \a util (see
 * zVecDataSelectRand()). It is an error if the set does not have two different vectors. A sampler
 * given by \a f is regarded as failing if it does not generate a sample different from the first one
 * in ZM_GNG_INIT_MAX_TRIAL trials.
 *
 * _zGNGInit() is the same with zGNGInit() except that it returns the reason of a failure, which is
 * used by the C++ constructor.
 * \return
 * zGNGInit() returns a pointer \a gng if it succeeds. If it fails to allocate memory or the sampler
 * fails, it returns the null pointer.
 * _zGNGInit() returns ZM_GNG_INIT_SUCCESS if it succeeds, ZM_GNG_INIT_ALLOC_ERROR if it fails to
 * allocate memory, or ZM_GNG_INIT_SAMPLE_ERROR if the sampler fails.
 */
#define ZM_GNG_INIT_MAX_TRIAL 20
typedef enum{
  ZM_GNG_INIT_SUCCESS = 0,
  ZM_GNG_INIT_ALLOC_ERROR,
  ZM_GNG_INIT_SAMPLE_ERROR
} zGNGInitResult;
__ZM_EXPORT zGNGInitResult _zGNGInit(zGNG *gng, int dim, zVec (* f)(zVec,void*), void *util);
__ZM_EXPORT zGNG *zGNGInit(zGNG *gng, int dim, zVec (* f)(zVec,void*), void *util);

/*! \brief destroy Growing Neural Gas.
 *
 * zGNGDestroy() destroys a Growing Neural Gas \a gng. It can be applied to \a gng that zGNGInit()
 * failed to initialize, and also twice.
 * \return
 * zGNGDestroy() returns no value.
 */
__ZM_EXPORT void zGNGDestroy(zGNG *gng);

/*! \brief update Growing Neural Gas.
 *
 * zGNGUpdate() adapts a Growing Neural Gas \a gng to samples generated by the sampler with a
 * utility pointer \a util as many times as the batch trial size, and then inserts a new unit.
 * Errors of all units are decreased at every sample.
 * \return
 * zGNGUpdate() returns false if it fails to allocate memory or the sampler fails. Otherwise, true is
 * returned.
 */
__ZM_EXPORT bool zGNGUpdate(zGNG *gng, void *util);

/* for debug */
__ZM_EXPORT void zGNGFPrint(FILE *fp, const zGNG *gng);
__ZM_EXPORT void zGNGFWrite(FILE *fp, const zGNG *gng);

/*! \} */

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zGNG::zGNG() : batch_trial_size{ZM_GNG_DEFAULT_BATCH_TRIAL_SIZE}, lifetime{ZM_GNG_DEFAULT_LIFETIME},
  extention_coeff_closest{ZM_GNG_DEFAULT_EXTENTION_COEFF_CLOSEST}, extention_coeff_neighbor{ZM_GNG_DEFAULT_EXTENTION_COEFF_NEIGHBOR},
  error_reduction_ratio1{ZM_GNG_DEFAULT_REDUCTION_RATIO1}, error_reduction_ratio2{ZM_GNG_DEFAULT_REDUCTION_RATIO2},
  sampler{NULL}, _v{NULL} {}
inline zGNG::zGNG(int dim, zVec (* f)(zVec,void*), void *util) : zGNG(){
  if( dim < 1 ) throw std::invalid_argument( "zGNG: invalid dimension" );
  switch( _zGNGInit( this, dim, f, util ) ){
  case ZM_GNG_INIT_ALLOC_ERROR:  throw std::bad_alloc();
  case ZM_GNG_INIT_SAMPLE_ERROR: throw zm::sampling_error( "zGNG: " ZM_ERR_GNG_SAMPLE );
  default: ;
  }
}
inline zGNG::~zGNG(){ zGNGDestroy( this ); }
inline zGNG *zGNG::init(int dim, zVec (* f)(zVec,void*), void *util){
  zGNGDestroy( this );
  return zGNGInit( this, dim, f, util );
}
inline void zGNG::destroy(){ zGNGDestroy( this ); }
inline bool zGNG::update(void *util){ return zGNGUpdate( this, util ); }
inline int zGNG::unitNum() const { return zGNGUnitNum( this ); }
inline int zGNG::edgeNum() const { return zGNGEdgeNum( this ); }
inline void zGNG::setBatchTrialSize(int s){ zGNGSetBatchTrialSize( this, s ); }
inline void zGNG::setLifetime(int lt){ zGNGSetLifetime( this, lt ); }
inline void zGNG::setExtentionCoeffClosest(double e){ zGNGSetExtentionCoeffClosest( this, e ); }
inline void zGNG::setExtentionCoeffNeighbor(double e){ zGNGSetExtentionCoeffNeighbor( this, e ); }
inline void zGNG::setErrorReductionRatio1(double r){ zGNGSetErrorReductionRatio1( this, r ); }
inline void zGNG::setErrorReductionRatio2(double r){ zGNGSetErrorReductionRatio2( this, r ); }
inline void zGNG::setSampler(zVec (* s)(zVec,void*)){ zGNGSetSampler( this, s ); }
inline void zGNG::fprint(FILE *fp) const { zGNGFPrint( fp, this ); }
inline void zGNG::fwrite(FILE *fp) const { zGNGFWrite( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_GRAPH_GNG_H__ */
