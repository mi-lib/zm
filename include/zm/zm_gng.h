/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_gng.h
 * \brief Growing Neural Gas.
 * \author Zhidao
 */

#ifndef __ZM_GNG_H__
#define __ZM_GNG_H__

#include <zm/zm_vec.h>

/* ********************************************************** */
/*! \defgroup GNG
 * \{ *//* ************************************************** */

ZEDA_DECL_LIST_CLASS( zGNGUnitList, zGNGUnit );

/*! \brief edge class */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNGEdgeData ){
  int age;
  zGNGUnit *unit1;
  zGNGUnit *unit2;
};

ZEDA_DEF_LIST_CLASS( zGNGEdgeList, zGNGEdge, zGNGEdgeData );
ZEDA_DEF_LIST_CLASS( zGNGEdgePtrList, zGNGEdgePtr, zGNGEdgeData* );

/*! \brief unit class */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNGUnitData ){
  zVec v;
  double error;
  zGNGEdgePtrList eplist;
};

ZEDA_DEF_DECLED_LIST_CLASS( zGNGUnitList, zGNGUnit, zGNGUnitData );

#define ZM_GNG_DEFAULT_BATCH_TRIAL_SIZE         100
#define ZM_GNG_DEFAULT_LIFETIME                  50
#define ZM_GNG_DEFAULT_EXTENTION_COEFF_CLOSEST    0.2
#define ZM_GNG_DEFAULT_EXTENTION_COEFF_NEIGHBOR   0.006
#define ZM_GNG_DEFAULT_REDUCTION_RATIO1           0.5
#define ZM_GNG_DEFAULT_REDUCTION_RATIO2           0.995

/*! \brief Growing Neural Gas class.
 *
 * The original paper about the algorithm is:
 * Bernd Fritzke, A Growing Neural Gas Learns Topology, in Proceedings of the 7th
 * International Conference on Neural Information Processing Systems, pp. 625-632, 1994.
 *
 * In C++, zGNG(dim, f, util) initializes a Growing Neural Gas of \a dim-dimensional vectors (see
 * zGNGInit()), and the destructor destroys it. It throws std::invalid_argument if \a dim is not
 * positive, and std::bad_alloc if it fails to allocate memory. A Growing Neural Gas can be neither
 * copied nor moved. The methods return the same with the corresponding functions and macros, where
 * init() destroys the previous one in advance.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGNG ){
  zGNGUnitList unitlist;
  zGNGEdgeList edgelist;
  int batch_trial_size;
  int lifetime;
  double extention_coeff_closest;
  double extention_coeff_neighbor;
  double error_reduction_ratio1;
  double error_reduction_ratio2;
  zVec (* sampler)(zVec,void*);
  zVec _v;
  zVec _vm;
#ifdef __cplusplus
  zGNG();
  zGNG(int dim, zVec (* f)(zVec,void*)=NULL, void *util=NULL);
  zGNG(const zGNG &) = delete;
  zGNG &operator=(const zGNG &) = delete;
  ~zGNG();
  zGNG *init(int dim, zVec (* f)(zVec,void*)=NULL, void *util=NULL);
  bool destroy();
  bool update(void *util);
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

#define zGNGSetBatchTrialSize(gng,s)         ( (gng)->batch_trial_size = (s) )
#define zGNGSetLifetime(gng,lt)              ( (gng)->lifetime = (lt) )
#define zGNGSetExtentionCoeffClosest(gng,e)  ( (gng)->extention_coeff_closest = (e) )
#define zGNGSetExtentionCoeffNeighbor(gng,e) ( (gng)->extention_coeff_neighbor = (e) )
#define zGNGSetErrorReductionRatio1(gng,r)   ( (gng)->error_reduction_ratio1 = (r) )
#define zGNGSetErrorReductionRatio2(gng,r)   ( (gng)->error_reduction_ratio2 = (r) )
#define zGNGSetSampler(gng,s)                ( (gng)->sampler = (s) )

__BEGIN_DECLS

/*! \brief initialize Growing Neural Gas. */
__ZM_EXPORT zGNG *zGNGInit(zGNG *gng, int dim, zVec (* f)(zVec,void*), void *util);

/*! \brief destroy Growing Neural Gas.
 *
 * zGNGDestroy() destroys a Growing Neural Gas \a gng. It can be applied to \a gng that zGNGInit()
 * failed to initialize, and also twice.
 * \return
 * zGNGDestroy() returns the false value if a unit that has edges remains, which does not happen in
 * the normal use, or the true value otherwise.
 */
__ZM_EXPORT bool zGNGDestroy(zGNG *gng);

/*! \brief update Growing Neural Gas. */
__ZM_EXPORT bool zGNGUpdate(zGNG *gng, void *util);

/* for debug */

__ZM_EXPORT void zGNGFPrint(FILE *fp, const zGNG *gng);
__ZM_EXPORT void zGNGFWrite(FILE *fp, const zGNG *gng);

/*! \} */

__END_DECLS

#ifdef __cplusplus
inline zGNG::zGNG() : batch_trial_size{ZM_GNG_DEFAULT_BATCH_TRIAL_SIZE}, lifetime{ZM_GNG_DEFAULT_LIFETIME},
  extention_coeff_closest{ZM_GNG_DEFAULT_EXTENTION_COEFF_CLOSEST}, extention_coeff_neighbor{ZM_GNG_DEFAULT_EXTENTION_COEFF_NEIGHBOR},
  error_reduction_ratio1{ZM_GNG_DEFAULT_REDUCTION_RATIO1}, error_reduction_ratio2{ZM_GNG_DEFAULT_REDUCTION_RATIO2},
  sampler{NULL}, _v{NULL}, _vm{NULL} {}
inline zGNG::zGNG(int dim, zVec (* f)(zVec,void*), void *util) : zGNG(){
  if( dim < 1 ) throw std::invalid_argument( "zGNG: invalid dimension" );
  if( !zGNGInit( this, dim, f, util ) ) throw std::bad_alloc();
}
inline zGNG::~zGNG(){ zGNGDestroy( this ); }
inline zGNG *zGNG::init(int dim, zVec (* f)(zVec,void*), void *util){
  zGNGDestroy( this );
  return zGNGInit( this, dim, f, util );
}
inline bool zGNG::destroy(){ return zGNGDestroy( this ); }
inline bool zGNG::update(void *util){ return zGNGUpdate( this, util ); }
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

#endif /* __ZM_GNG_H__ */
