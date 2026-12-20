/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_mva_gmm.h
 * \brief multivariate analysis analysis: Gaussian mixture model
 * \author Zhidao
 */

#ifndef __ZM_MVA_GMM__
#define __ZM_MVA_GMM__

/* NOTE: never include this header file in user programs. */

/*! \struct zGMMUnit
 * \brief Gaussian model unit class.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGMMUnit ){
  zVec core;   /*!< core vector */
  zMat cov;    /*!< variance-covariance matrix */
  double weight;
  /*! \cond */
  zMat _cov_inv; /* inverse of covariance matrix */
  zVec _ci_e;    /* error multiplied by inverse of covariance */
  double _cov_det; /* determinant of covariance */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief initialize a unit Gaussian model. */
__ZM_EXPORT zGMMUnit *zGMMUnitInit(zGMMUnit *gu);

/*! \brief allocate internal vectors and matrices of a unit Gaussian model. */
__ZM_EXPORT zGMMUnit *zGMMUnitAlloc(zGMMUnit *gu, int core_size, int error_size);

/*! \brief free internal vectors and matrices of a unit Gaussian model. */
__ZM_EXPORT void zGMMUnitFree(zGMMUnit *gu);

__END_DECLS

/*! \struct zGMMList
 * \brief list of Gaussian models.
 */
ZEDA_DEF_LIST_CLASS( zGMMList, zGMMListCell, zGMMUnit );

/*! \struct zGMM
 * \brief Gaussian mixture model class.
 *
 * In C++, zGMM(k, size) initializes a Gaussian mixture model of \a k Gaussians on \a size-dimensional
 * vectors (see zGMMInit()), and the destructor destroys it. It throws std::invalid_argument if \a k or
 * \a size is not positive, and std::bad_alloc if it fails to allocate memory. A model can be neither
 * copied nor moved. The methods return the same with the corresponding functions, where init() destroys
 * the previous model in advance. size() is the number of Gaussian models.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zGMM ){
  zGMMList glist; /*!< list of Gaussian models */
  zVecClusterMethod method; /*!< methods for clustering */
  double log_likelihood; /*!< log-likelihood */
#ifdef __cplusplus
  zGMM();
  zGMM(int k, int size);
  zGMM(const zGMM &) = delete;
  zGMM &operator=(const zGMM &) = delete;
  ~zGMM();
  zGMM *init(int k, int size);
  void destroy();
  bool setErrorFunc(int error_size, zVec (* error_fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util);
  bool setDistFunc(double (* dist_fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util);
  bool setCoreFunc(int core_size, zVec (* core_fp)(const zVecClusterMethod*,const zVecAddrList*,void*,zVec), void *util);
  bool setLoadedMeanFunc(zVec (* lm_fp)(const zVecClusterMethod*,const zVecAddrList*,const double[],double,void*,zVec), void *util);
  bool setMethodLS(void *util);
  zGMM *createEM(const zVecList *points);
  double aic() const;
  double bic(const zVecAddrList *sample) const;
  double pdf(const zVec p) const;
  int classify(const zVec p) const;
  int size() const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize a Gaussian mixture model */
__ZM_EXPORT zGMM *zGMMInit(zGMM *gmm, int k, int size);

#define zGMMErrorF(gmm,v1,v2)          zVecClusterMethodErrorF( &(gmm)->method, v1, v2 )
#define zGMMDistF(gmm,v1,v2)           zVecClusterMethodDistF( &(gmm)->method, v1, v2 )
#define zGMMCoreF(gmm,vl,c)            zVecClusterMethodCoreF( &(gmm)->method, vl, c )
#define zGMMLoadedMeanF(gmm,vl,l,nk,m) zVecClusterMethodLoadedMeanF( &(gmm)->method, vl, l, nk, m )

__ZM_EXPORT bool zGMMSetErrorFunc(zGMM *gmm, int error_size, zVec (* error_fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util);
__ZM_EXPORT bool zGMMSetDistFunc(zGMM *gmm, double (* dist_fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util);
__ZM_EXPORT bool zGMMSetCoreFunc(zGMM *gmm, int core_size, zVec (* core_fp)(const zVecClusterMethod*,const zVecAddrList*,void*,zVec), void *util);
__ZM_EXPORT bool zGMMSetLoadedMeanFunc(zGMM *gmm, zVec (* lm_fp)(const zVecClusterMethod*,const zVecAddrList*,const double[],double,void*,zVec), void *util);

/*! \brief set functions to cluster data based on the linear-sum for Gaussian mixture model. */
__ZM_EXPORT bool zGMMSetMethodLS(zGMM *gmm, void *util);

/*! \brief destroy a Gaussian mixture model */
__ZM_EXPORT void zGMMDestroy(zGMM *gmm);

/*! \brief create a Gaussian mixture model based on EM algorithm */
__ZM_EXPORT zGMM *zGMMCreateEM(zGMM *gmm, const zVecList *points);

/*! \brief probability density of a Gaussian mixture model.
 *
 * zGMMPDF() computes the probability density of a Gaussian mixture model \a gmm at a point \a p,
 * namely, the sum of the densities of Gaussian models weighted by their weights.
 * zGMMClassify() finds the Gaussian model that most likely generates \a p, namely, the one that
 * gives the maximum weighted density at \a p. The Gaussian models are counted from the head of
 * gmm->glist.
 * \return
 * zGMMPDF() returns the probability density.
 * zGMMClassify() returns the index of the Gaussian model, or -1 if \a gmm has no Gaussian model.
 */
__ZM_EXPORT double zGMMPDF(zGMM *gmm, const zVec p);
__ZM_EXPORT int zGMMClassify(zGMM *gmm, const zVec p);

/*! \brief Akaike's Information Criterion. */
__ZM_EXPORT double zGMMAIC(const zGMM *gmm);

/*! \brief Bayesian Information Criterion. */
__ZM_EXPORT double zGMMBIC(const zGMM *gmm, const zVecAddrList *sample);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zGMM::zGMM() : log_likelihood{-HUGE_VAL} { zVecClusterMethodInit( &method ); }
inline zGMM::zGMM(int k, int size) : zGMM(){
  if( k < 1 || size < 1 ) throw std::invalid_argument( "zGMM: invalid number of Gaussians or size" );
  if( !zGMMInit( this, k, size ) ) throw std::bad_alloc();
}
inline zGMM::~zGMM(){ zGMMDestroy( this ); }
inline zGMM *zGMM::init(int k, int size){
  zGMMDestroy( this );
  return zGMMInit( this, k, size );
}
inline void zGMM::destroy(){ zGMMDestroy( this ); }
inline bool zGMM::setErrorFunc(int error_size, zVec (* error_fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util){ return zGMMSetErrorFunc( this, error_size, error_fp, util ); }
inline bool zGMM::setDistFunc(double (* dist_fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util){ return zGMMSetDistFunc( this, dist_fp, util ); }
inline bool zGMM::setCoreFunc(int core_size, zVec (* core_fp)(const zVecClusterMethod*,const zVecAddrList*,void*,zVec), void *util){ return zGMMSetCoreFunc( this, core_size, core_fp, util ); }
inline bool zGMM::setLoadedMeanFunc(zVec (* lm_fp)(const zVecClusterMethod*,const zVecAddrList*,const double[],double,void*,zVec), void *util){ return zGMMSetLoadedMeanFunc( this, lm_fp, util ); }
inline bool zGMM::setMethodLS(void *util){ return zGMMSetMethodLS( this, util ); }
inline zGMM *zGMM::createEM(const zVecList *points){ return zGMMCreateEM( this, points ); }
inline double zGMM::aic() const { return zGMMAIC( this ); }
inline double zGMM::bic(const zVecAddrList *sample) const { return zGMMBIC( this, sample ); }
inline double zGMM::pdf(const zVec p) const { return zGMMPDF( const_cast<zGMM*>( this ), p ); }
inline int zGMM::classify(const zVec p) const { return zGMMClassify( const_cast<zGMM*>( this ), p ); }
inline int zGMM::size() const { return zListSize( &glist ); }
#endif /* __cplusplus */

#endif /* __ZM_MVA_GMM__ */
