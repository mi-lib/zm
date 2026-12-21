/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_mva.h
 * \brief multivariate analysis analysis.
 * \author Zhidao
 */

#ifndef __ZM_MVA_H__
#define __ZM_MVA_H__

#include <zm/zm_data.h>
#include <zm/zm_vec_data.h>
#include <zm/zm_mat_eig.h>

__BEGIN_DECLS

/*! \brief minimum and maximum of all vectors in a set.
 *
 * zVecDataMinMax() finds the minimum and maximum values of each component of vectors in a set \a data
 * and put them into \a min and \a max, respectively.
 * In other words, vectors \a min and \a max are composed from the minimum and maximum values of each
 * component.
 * \return
 * zVecDataMinMax() returns the true value if \a data is not empty and \a min, \a max and vectors in
 * \a data have the same size. Otherwise, it returns the false value.
 */
__ZM_EXPORT bool zVecDataMinMax(zVecData *data, zVec min, zVec max);

/*! \brief sum up all vectors in a set.
 *
 * zVecDataSum() sums up all vectors of a set \a data to \a sum.
 * \return
 * zVecDataSum() returns a pointer \a sum, or the null pointer if the sizes of \a sum and vectors in
 * \a data do not match.
 */
__ZM_EXPORT zVec zVecDataSum(zVecData *data, zVec sum);

/*! \brief mean of all vectors in a set.
 *
 * zVecDataMean() computes the mean vector \a mean of a set \a data.
 * \return
 * zVecDataMean() returns a pointer \a mean, or the null pointer if \a data is empty or the sizes of
 * \a mean and vectors in \a data do not match.
 */
__ZM_EXPORT zVec zVecDataMean(zVecData *data, zVec mean);

/*! \brief variance of all vectors in a set.
 *
 * zVecDataVar() computes the variance of all vectors of a set \a data with respect to a given mean
 * vector \a mean.
 * \return
 * zVecDataVar() returns the computed variance. If \a data is empty or the sizes of \a mean and
 * vectors in \a data do not match, HUGE_VAL is returned.
 */
__ZM_EXPORT double zVecDataVar(zVecData *data, zVec mean);

/*! \brief mean and variance of all vectors in a set.
 *
 * zVecDataMeanVar() simultaneously computes the mean vector and the variance of a set \a data. The
 * former is stored in \a mean and the latter is returned by the function.
 * \return
 * zVecDataMeanVar() returns the computed variance. If \a data is empty or the sizes of \a mean and
 * vectors in \a data do not match, HUGE_VAL is returned.
 */
__ZM_EXPORT double zVecDataMeanVar(zVecData *data, zVec mean);

/*! \brief variance-covariance matrix of all vectors in a set.
 *
 * zVecDataCov() computes the variance-covariance matrix of all vectors of a set \a data with respect
 * to a given mean vector \a mean. The result is stored in \a cov.
 * \return
 * zVecDataCov() returns a pointer \a cov, or the null pointer if \a data is empty or the sizes of
 * \a mean, \a cov and vectors in \a data do not match.
 */
__ZM_EXPORT zMat zVecDataCov(zVecData *data, zVec mean, zMat cov);

/*! \brief mean and variance-covariance matrix of all vectors in a set.
 *
 * zVecDataMeanCov() simultaneously computes the mean vector and the variance-covariance matrix of
 * a set \a data. The former is stored in \a mean and the latter in \a cov.
 * \return
 * zVecDataMeanCov() returns a pointer \a cov, or the null pointer if \a data is empty or the sizes
 * of \a mean, \a cov and vectors in \a data do not match.
 */
__ZM_EXPORT zMat zVecDataMeanCov(zVecData *data, zVec mean, zMat cov);

/*! \brief principal component analysis.
 *
 * zVecDataPCA() computes the mean vector, the score and the loading of a set of vector points
 * \a points through the principal component analysis, and store them into \a mean, \a score,
 * and \a loading, respectively.
 * The scores, namely, the variances along the principal axes, are sorted in descending order, and
 * the columns of \a loading are the corresponding principal axes.
 * \a cr is the threshold of the cumulative contribution ratio. The first n principal components are
 * regarded as significant, where n is the smallest number with which the ratio of the sum of the first
 * n scores to the sum of all the scores is not less than \a cr.
 * \return
 * zVecDataPCA() returns the number of significant principal components. If \a points is empty, the
 * sizes of \a mean, \a score and \a loading do not match the size of the vectors, or the
 * diagonalization fails, it returns -1.
 */
__ZM_EXPORT int zVecDataPCA(zVecData *points, double cr, zVec mean, zVec score, zMat loading);

/*! \brief generate vectors from normal distribution.
 *
 * zVecDataAddRandND() randomly generates \a n vectors that follow normal distribution defined by
 * a mean vector \a mean and a variance-covariance matrix \a cov, and adds them to a set \a data.
 * zVecDataGenRandND() clears \a data, and adds \a n vectors generated in the same way.
 * \a data has to own vectors, namely, it has to be created by zVecDataInitArray() or
 * zVecDataInitList(). These functions fail if \a data does not own vectors, or the sizes of \a mean,
 * \a cov and vectors in \a data are inconsistent.
 * \return
 * zVecDataAddRandND() and zVecDataGenRandND() return the number of vectors actually added to \a data.
 * If \a data becomes full or they internally fail to allocate memory, a smaller number than \a n is
 * returned. If they fail, 0 is returned.
 * \sa
 * zVecDataOwnsVectors, zVecDataClear
 */
__ZM_EXPORT int zVecDataAddRandND(zVecData *data, int n, zVec mean, zMat cov);
__ZM_EXPORT int zVecDataGenRandND(zVecData *data, int n, zVec mean, zMat cov);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace mva {
inline bool minMax(zVecData *data, zVec min, zVec max){ return zVecDataMinMax( data, min, max ); }
inline zVec sum(zVecData *data, zVec sum){ return zVecDataSum( data, sum ); }
inline zVec mean(zVecData *data, zVec mean){ return zVecDataMean( data, mean ); }
inline double var(zVecData *data, zVec mean){ return zVecDataVar( data, mean ); }
inline double meanVar(zVecData *data, zVec mean){ return zVecDataMeanVar( data, mean ); }
inline zMat cov(zVecData *data, zVec mean, zMat cov){ return zVecDataCov( data, mean, cov ); }
inline zMat meanCov(zVecData *data, zVec mean, zMat cov){ return zVecDataMeanCov( data, mean, cov ); }
inline int pca(zVecData *points, double cr, zVec mean, zVec score, zMat loading){ return zVecDataPCA( points, cr, mean, score, loading ); }
inline int addRandND(zVecData *data, int n, zVec mean, zMat cov){ return zVecDataAddRandND( data, n, mean, cov ); }
inline int genRandND(zVecData *data, int n, zVec mean, zMat cov){ return zVecDataGenRandND( data, n, mean, cov ); }
} } /* namespace zm::mva */
#endif /* __cplusplus */

#include <zm/zm_mva_ransac.h>
#include <zm/zm_mva_cluster.h>
#include <zm/zm_mva_gmm.h>

#endif /* __ZM_MVA_H__ */
