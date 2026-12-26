/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_mva_cluster.h
 * \brief multivariate analysis analysis : clustering.
 * \author Zhidao
 */

#ifndef __ZM_MVA_CLUSTER_H__
#define __ZM_MVA_CLUSTER_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zVecCluster
 * \brief vecter cluster class.
 *
 * A cluster is created and destroyed by zVecMultiCluster. In C++, size() is the number of samples,
 * and the other methods return the same with the corresponding functions.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zVecCluster ){
  zVecAddrList vlist; /*!< \brief list of vectors */
  zVec core;          /*!< \brief core vector of the cluster */
  double var;         /*!< \brief variance */
  /*! \cond */
  double *_sil;       /* silhouettes */
  /*! \endcond */
#ifdef __cplusplus
  int size() const;
  double maxSilhouette() const;
  void fprint(FILE *fp=stdout) const;
  void valueFPrint(FILE *fp=stdout) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zVecClusterSampleList(c) ( &(c)->vlist )
#define zVecClusterCore(c)       (c)->core
#define zVecClusterVar(c)        (c)->var

/*! \brief create a vector cluster */
__ZM_EXPORT zVecCluster *zVecClusterCreate(zVecCluster *c, int core_size);

/*! \brief destroy a vector cluster */
__ZM_EXPORT void zVecClusterDestroy(zVecCluster *c);

/*! \brief the maximum silhouette in a cluster. */
__ZM_EXPORT double zVecClusterMaxSilhouette(const zVecCluster *c);

/*! \brief print a vector cluster to a file */
__ZM_EXPORT void zVecClusterFPrint(FILE *fp, const zVecCluster *c);
__ZM_EXPORT void zVecClusterValueFPrint(FILE *fp, const zVecCluster *c);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline int zVecCluster::size() const { return zListSize( &vlist ); }
inline double zVecCluster::maxSilhouette() const { return zVecClusterMaxSilhouette( this ); }
inline void zVecCluster::fprint(FILE *fp) const { zVecClusterFPrint( fp, this ); }
inline void zVecCluster::valueFPrint(FILE *fp) const { zVecClusterValueFPrint( fp, this ); }
#endif /* __cplusplus */

/*! \struct zVecClusterMethod
 * \brief methods for core and error computation.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zVecClusterMethod ){
  /*! \cond */
  zVec error; /* error vector */
  zVec (* error_fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec); /* error function */
  void *error_util;
  double (* dist_fp)(const zVecClusterMethod*,const zVec,const zVec,void*); /* distance function */
  void *dist_util;
  int core_size; /* size of the core vector */
  zVec (* core_fp)(const zVecClusterMethod*,zVecData*,void*,zVec); /* a function to find core */
  void *core_util;
  /* for GMM */
  zVec (* lm_fp)(const zVecClusterMethod*,zVecData*,const double[],double,void*,zVec); /* loaded mean function */
  void *lm_util;
  zVec _lerr; /* workspace for loaded error vector */
  /*! \endcond */
};

__BEGIN_DECLS

#define zVecClusterMethodErrorF(cm,v1,v2) (cm)->error_fp( cm, (v1), (v2), (cm)->error_util, (cm)->error )
#define zVecClusterMethodDistF(cm,v1,v2)  (cm)->dist_fp( cm, (v1), (v2), (cm)->dist_util )
#define zVecClusterMethodCoreF(cm,vl,c)   (cm)->core_fp( cm, (vl), (cm)->core_util, (c) )
#define zVecClusterMethodLoadedMeanF(cm,vl,l,nk,m) (cm)->lm_fp( cm, (vl), (l), (nk), (cm)->lm_util, (m) )

/* methods for clustering based on linear-sum. */
__ZM_EXPORT zVec zVecClusterErrorLS(const zVecClusterMethod *method, const zVec p, const zVec core, void *dummy, zVec err);
__ZM_EXPORT zVec zVecClusterCoreLS(const zVecClusterMethod *method, zVecData *pl, void *dummy, zVec core);
__ZM_EXPORT zVec zVecClusterLoadedMeanLS(const zVecClusterMethod *method, zVecData *pl, const double load[], double n, void *dummy, zVec mean);

/*! \brief initialize methods for clustering. */
__ZM_EXPORT void zVecClusterMethodInit(zVecClusterMethod *method);

/*! \brief set default methods for clustering, which are the same with zVecClusterMethodSetMean(). */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetDefault(zVecClusterMethod *method, int size);

/*! \brief set methods for clustering of \a size dimensional samples, where the core of a cluster is the
 * mean (zVecClusterMethodSetMean()) or the medoid (zVecClusterMethodSetMedoid()) of samples, the error
 * between a sample and a core is their difference, and the distance between samples is the Euclidean one. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetMean(zVecClusterMethod *method, int size);
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetMedoid(zVecClusterMethod *method, int size);

/*! \brief set a function to find core of a cluster. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetCoreFunc(zVecClusterMethod *method, int core_size, zVec (* fp)(const zVecClusterMethod*,zVecData*,void*,zVec), void *util);
/*! \brief set a function to compute error of a sample in a cluster. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetErrorFunc(zVecClusterMethod *method, int error_size, zVec (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util);
/*! \brief set a function to compute the distance between two samples in a cluster. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetDistFunc(zVecClusterMethod *method, double (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util);
/*! \brief set a function to compute the loaded mean of samples (for GMM). */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetLoadedMeanFunc(zVecClusterMethod *method, zVec (* mean_l_fp)(const zVecClusterMethod*,zVecData*,const double[],double,void*,zVec), void *util);

/*! \brief set methods of linear-sum for clustering. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodSetLS(zVecClusterMethod *method, void *util);

/*! \brief copy methods for clustering. */
__ZM_EXPORT zVecClusterMethod *zVecClusterMethodCopy(const zVecClusterMethod *src, zVecClusterMethod *dest);

/*! \brief destroy methods for clustering. */
__ZM_EXPORT void zVecClusterMethodDestroy(zVecClusterMethod *method);

__END_DECLS

/*! \struct zVecClusterList
 * \brief list of vecter clusters.
 */
ZEDA_DEF_LIST_CLASS( zVecClusterList, zVecClusterListCell, zVecCluster );

/*! \struct zVecMultiCluster
 * \brief multiple vector clusters.
 *
 * In C++, zVecMultiCluster(size) initializes multiple clusters of \a size dimensional samples (see
 * zVecMultiClusterInit()), and the destructor destroys them. It throws std::invalid_argument if \a size
 * is not positive, and std::bad_alloc if it fails to allocate memory. zVecMultiCluster() makes empty
 * clusters without methods, which have to be initialized by init(). Multiple clusters can be moved
 * by the move constructor or moveto(), but cannot be copied. size() is the number of clusters. The other
 * methods return the same with the corresponding functions, where init() destroys the previous
 * clusters and methods in advance. valueFPrint() and coreFPrint() correspond to
 * zVecMultiClusterValueFPrint() and zVecMultiClusterCoreFPrint().
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zVecMultiCluster ){
  zVecClusterList clist;    /*!< a list of clusters */
  zVecClusterMethod method; /*!< methods for core and error computation */
#ifdef __cplusplus
  zVecMultiCluster();
  explicit zVecMultiCluster(int size);
  zVecMultiCluster(zVecMultiCluster &&src) noexcept;
  zVecMultiCluster(const zVecMultiCluster &) = delete;
  zVecMultiCluster &operator=(const zVecMultiCluster &) = delete;
  ~zVecMultiCluster();
  zVecMultiCluster *init(int size);
  void destroy();
  bool moveto(zVecMultiCluster *dest);
  bool moveto(zVecMultiCluster &dest);
  zVecClusterMethod *setErrorFunc(int error_size, zVec (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util);
  zVecClusterMethod *setDistFunc(double (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util);
  zVecClusterMethod *setCoreFunc(int core_size, zVec (* fp)(const zVecClusterMethod*,zVecData*,void*,zVec), void *util);
  zVecClusterMethod *setLS(void *util);
  zVecClusterMethod *setMean(int size);
  zVecClusterMethod *setMedoid(int size);
  int kmeans(zVecData *points, int k);
  int kmeansKKZ(zVecData *points, int k);
  int kmedoids(zVecData *points, int k);
  int xmeans(zVecData *points, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*));
  int xmeansDensity(zVecData *points);
  int xmeansBIC(zVecData *points);
  double meanSilhouette();
  double evenness() const;
  int size() const;
  void fprint(FILE *fp=stdout) const;
  void valueFPrint(FILE *fp[]) const;
  void coreFPrint(FILE *fp[]) const;
  bool valuePrintFile(const char *basename) const;
  bool silhouettePrintFile(const char *basename) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

#define zVecMultiClusterClusterList(mc) ( &(mc)->clist )

/*! \brief initialize multiple vector clusters.
 *
 * zVecMultiClusterInit() intializes a multiple clusters \a mc.
 * \a size is the size of core vector, i.e., adjoint vector to samples, of a cluster, which is also
 * assigned to the size of error vector.
 * \return
 * zVecMultiClusterInit() returns a pointer \a mc if it succeeds to initialize \a mc.
 * Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zVecMultiCluster *zVecMultiClusterInit(zVecMultiCluster *mc, int size);

#define zVecMultiClusterErrorF(mc,v1,v2) zVecClusterMethodErrorF( &(mc)->method, v1, v2 )
#define zVecMultiClusterDistF(mc,v1,v2)  zVecClusterMethodDistF( &(mc)->method, v1, v2 )
#define zVecMultiClusterCoreF(mc,vl,c)   zVecClusterMethodCoreF( &(mc)->method, vl, c )

#define zVecMultiClusterSetErrorFunc(mc,se,fp,util) zVecClusterMethodSetErrorFunc( &(mc)->method, (se), (fp), (util) )
#define zVecMultiClusterSetDistFunc(mc,fp,util)     zVecClusterMethodSetDistFunc( &(mc)->method, (fp), (util) )
#define zVecMultiClusterSetCoreFunc(mc,sc,fp,util)  zVecClusterMethodSetCoreFunc( &(mc)->method, (sc), (fp), (util) )

#define zVecMultiClusterSetLS(mc,util)       zVecClusterMethodSetLS( &(mc)->method, (util) )
#define zVecMultiClusterSetMean(mc,size)     zVecClusterMethodSetMean( &(mc)->method, (size) )
#define zVecMultiClusterSetMedoid(mc,size)   zVecClusterMethodSetMedoid( &(mc)->method, (size) )

/*! \brief allocate a set of vector clusters.
 *
 * zVecMultiClusterAlloc() allocates memory for multiple clusters \a mc.
 * \a n is the number of clusters. \a mc has to be initialized by zVecMultiClusterInit() in advance.
 * The clusters that \a mc already has are destroyed, while the methods are kept.
 * \return
 * zVecMultiClusterAlloc() returns the pointer \a mc if it succeeds to allocate
 * memory. Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zVecMultiCluster *zVecMultiClusterAlloc(zVecMultiCluster *mc, int n);

/*! \brief copy methods of a multiple cluster to another. */
#define zVecMultiClusterMethodCopy(src,dest) zVecClusterMethodCopy( &(src)->method, &(dest)->method )

/*! \brief move a multiple cluster to another.
 *
 * zVecMultiClusterMoveTo() moves clusters and methods of \a src to \a dest. The clusters and methods
 * that \a dest already has are destroyed in advance, and \a src becomes empty without methods.
 * \a dest has to be initialized in advance. No memory is allocated.
 * \return
 * zVecMultiClusterMoveTo() returns the true value.
 */
__ZM_EXPORT bool zVecMultiClusterMoveTo(zVecMultiCluster *src, zVecMultiCluster *dest);

/*! \brief destroy a set of vector clusters. */
__ZM_EXPORT void zVecMultiClusterDestroy(zVecMultiCluster *mc);

/*! \brief evenness of clusters.
 *
 * zVecMultiClusterEvenness() returns the measure of evenness, namely, the ratio of
 * the maximum number of clustered samples over the minimum, of a multiple
 * cluster \a mc. \a mc is more even if it has as close value to 1.
 * \return
 * zVecMultiClusterEvenness() returns the measure of evenness.
 */
__ZM_EXPORT double zVecMultiClusterEvenness(const zVecMultiCluster *mc);

/*! \brief print vectors in a set of vector clusters
 *
 * zVecMultiClusterFPrint() prints clusters of \a mc to a file \a fp.
 * zVecMultiClusterValueFPrint() and zVecMultiClusterCoreFPrint() print the vectors and the core
 * of the i-th cluster of \a mc to the i-th file of \a fp, respectively, which needs as many files
 * as the clusters.
 */
__ZM_EXPORT void zVecMultiClusterFPrint(FILE *fp, const zVecMultiCluster *mc);
__ZM_EXPORT void zVecMultiClusterValueFPrint(FILE *fp[], const zVecMultiCluster *mc);
__ZM_EXPORT void zVecMultiClusterCoreFPrint(FILE *fp[], const zVecMultiCluster *mc);

/*! \brief print vectors in a set of clusters to files with a common basename. */
__ZM_EXPORT bool zVecMultiClusterValuePrintFile(const zVecMultiCluster *mc, const char *basename);

/* ********************************************************** */
/*! \brief clustering based on K-means
 *//* ******************************************************* */

/*! \brief clustering of vectors by K-means.
 *
 * zVecMultiClusterKMeansKKZ() and zVecMultiClusterKMeans() make multiple clusters from a set of
 * samples based on K-means method. zVecMultiClusterKMeansKKZ() uses KKZ method for
 * initialization, while zVecMultiClusterKMeans() uses K-means++.
 * For both functions, the resulted clusters are stored in \a mc, which has to be initialized by
 * zVecMultiClusterInit() in advance. The previous clusters of \a mc are destroyed. \a points is the
 * set of the original samples to be clustered. The clusters refer to the vectors in \a points, which
 * have to be kept while the clusters are used. \a k is the number of clusters.
 * The core of a cluster and the error of a sample from the core are computed by the methods of \a mc.
 * \return
 * zVecMultiClusterKMeansKKZ() and zVecMultiClusterKMeans() return the number of iterations that
 * is taken in the K-means method. If they fail, -1 is returned.
 */
__ZM_EXPORT int zVecMultiClusterKMeansKKZ(zVecMultiCluster *mc, zVecData *points, int k);
__ZM_EXPORT int zVecMultiClusterKMeans(zVecMultiCluster *mc, zVecData *points, int k);

/*! \brief clustering of vectors by K-medoids.
 *
 * zVecMultiClusterKMedoids() makes multiple clusters from a set of samples based on K-medoids
 * method. It sets the methods of \a mc by zVecMultiClusterSetMedoid(), which remain after the call,
 * and calls zVecMultiClusterKMeans().
 * The resulted clusters are stored in \a mc. \a points is the set of the original samples to be
 * clustered. \a k is the number of clusters.
 * \return
 * zVecMultiClusterKMedoids() returns the number of iterations that is taken in the method.
 * If it fails, -1 is returned.
 * \sa
 * zVecMultiClusterKMeansKKZ, zVecMultiClusterKMeans
 */
__ZM_EXPORT int zVecMultiClusterKMedoids(zVecMultiCluster *mc, zVecData *points, int k);

/*! \brief compute the mean silhouette of a set of clusters. */
__ZM_EXPORT double zVecMultiClusterMeanSilhouette(zVecMultiCluster *mc);

/*! \brief print silhouettes of a set of vector clusters to files. */
__ZM_EXPORT bool zVecMultiClusterSilhouettePrintFile(const zVecMultiCluster *mc, const char *basename);

/* ********************************************************** */
/*! \brief clustering based on X-means
 *//* ******************************************************* */

/*! \brief clustering of vectors by X-means.
 *
 * zVecMultiClusterXMeans() makes multiple clusters from a set of samples \a points based on X-means
 * method, which recursively divides a cluster into two subclusters by K-means. \a testfunc(method, c,
 * c1, c2) tests if a cluster \a c is kept rather than divided into two subclusters \a c1 and \a c2,
 * namely, the division is cancelled if it returns the true value. A cluster with less than ten samples
 * is not divided, and a division that makes a subcluster with less than five samples is cancelled.
 * The resulted clusters are stored in \a mc. The clusters refer to the vectors in \a points.
 * zVecMultiClusterXMeansDensity() and zVecMultiClusterXMeansBIC() call zVecMultiClusterXMeans() with
 * the tests based on hyperdensity of clusters and BIC, respectively.
 * The test based on BIC assumes that samples of each cluster follow an isotropic Gaussian distribution,
 * so that an elongated cluster is likely to be divided into some clusters.
 * The test based on hyperdensity approximates the volume of a cluster by the largest error to the power
 * of the dimension. It is sensitive to outliers, and is not reliable for high-dimensional samples.
 *
 * The original paper about X-means is:
 * D. Pelleg and A. Moore, X-means: Extending K-means with Efficient Estimation of the Number of
 * Clusters, Proc. of the 17th Int. Conf. on Machine Learning, pp. 727-734, 2000.
 * \return
 * These functions return the number of iterations that is taken in the method. If they fail, -1 is
 * returned.
 */
__ZM_EXPORT int zVecMultiClusterXMeans(zVecMultiCluster *mc, zVecData *points, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*));

/*! \brief clustering of vectors by X-means based on hyperdensity of clusters. */
__ZM_EXPORT int zVecMultiClusterXMeansDensity(zVecMultiCluster *mc, zVecData *points);

/*! \brief clustering of vectors by X-means based on BIC */
__ZM_EXPORT int zVecMultiClusterXMeansBIC(zVecMultiCluster *mc, zVecData *points);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zVecMultiCluster::zVecMultiCluster(){
  zListInit( &clist );
  zVecClusterMethodInit( &method );
}
inline zVecMultiCluster::zVecMultiCluster(int size) : zVecMultiCluster(){
  if( size < 1 ) throw std::invalid_argument( "zVecMultiCluster: invalid size" );
  if( !zVecMultiClusterInit( this, size ) ) throw std::bad_alloc();
}
inline zVecMultiCluster::zVecMultiCluster(zVecMultiCluster &&src) noexcept : zVecMultiCluster(){ zVecMultiClusterMoveTo( &src, this ); }
inline zVecMultiCluster::~zVecMultiCluster(){ zVecMultiClusterDestroy( this ); }
inline zVecMultiCluster *zVecMultiCluster::init(int size){
  zVecMultiClusterDestroy( this );
  return zVecMultiClusterInit( this, size );
}
inline void zVecMultiCluster::destroy(){ zVecMultiClusterDestroy( this ); }
inline bool zVecMultiCluster::moveto(zVecMultiCluster *dest){ return zVecMultiClusterMoveTo( this, dest ); }
inline bool zVecMultiCluster::moveto(zVecMultiCluster &dest){ return zVecMultiClusterMoveTo( this, &dest ); }
inline zVecClusterMethod *zVecMultiCluster::setErrorFunc(int error_size, zVec (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*,zVec), void *util){ return zVecMultiClusterSetErrorFunc( this, error_size, fp, util ); }
inline zVecClusterMethod *zVecMultiCluster::setDistFunc(double (* fp)(const zVecClusterMethod*,const zVec,const zVec,void*), void *util){ return zVecMultiClusterSetDistFunc( this, fp, util ); }
inline zVecClusterMethod *zVecMultiCluster::setCoreFunc(int core_size, zVec (* fp)(const zVecClusterMethod*,zVecData*,void*,zVec), void *util){ return zVecMultiClusterSetCoreFunc( this, core_size, fp, util ); }
inline zVecClusterMethod *zVecMultiCluster::setLS(void *util){ return zVecMultiClusterSetLS( this, util ); }
inline zVecClusterMethod *zVecMultiCluster::setMean(int size){ return zVecMultiClusterSetMean( this, size ); }
inline zVecClusterMethod *zVecMultiCluster::setMedoid(int size){ return zVecMultiClusterSetMedoid( this, size ); }
inline int zVecMultiCluster::kmeans(zVecData *points, int k){ return zVecMultiClusterKMeans( this, points, k ); }
inline int zVecMultiCluster::kmeansKKZ(zVecData *points, int k){ return zVecMultiClusterKMeansKKZ( this, points, k ); }
inline int zVecMultiCluster::kmedoids(zVecData *points, int k){ return zVecMultiClusterKMedoids( this, points, k ); }
inline int zVecMultiCluster::xmeans(zVecData *points, bool (* testfunc)(const zVecClusterMethod*,const zVecCluster*,const zVecCluster*,const zVecCluster*)){ return zVecMultiClusterXMeans( this, points, testfunc ); }
inline int zVecMultiCluster::xmeansDensity(zVecData *points){ return zVecMultiClusterXMeansDensity( this, points ); }
inline int zVecMultiCluster::xmeansBIC(zVecData *points){ return zVecMultiClusterXMeansBIC( this, points ); }
inline double zVecMultiCluster::meanSilhouette(){ return zVecMultiClusterMeanSilhouette( this ); }
inline double zVecMultiCluster::evenness() const { return zVecMultiClusterEvenness( this ); }
inline int zVecMultiCluster::size() const { return zListSize( &clist ); }
inline void zVecMultiCluster::fprint(FILE *fp) const { zVecMultiClusterFPrint( fp, this ); }
inline void zVecMultiCluster::valueFPrint(FILE *fp[]) const { zVecMultiClusterValueFPrint( fp, this ); }
inline void zVecMultiCluster::coreFPrint(FILE *fp[]) const { zVecMultiClusterCoreFPrint( fp, this ); }
inline bool zVecMultiCluster::valuePrintFile(const char *basename) const { return zVecMultiClusterValuePrintFile( this, basename ); }
inline bool zVecMultiCluster::silhouettePrintFile(const char *basename) const { return zVecMultiClusterSilhouettePrintFile( this, basename ); }
#endif /* __cplusplus */

#endif /* __ZM_MVA_CLUSTER_H__ */
