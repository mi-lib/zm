/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_mva_ransac.h
 * \brief  multivariate analysis analysis: random sample consensus.
 * \author Zhidao
 */

#ifndef __ZM_MVA_RANSAC_H__
#define __ZM_MVA_RANSAC_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief RANSAC: random sample consensus.
 *
 * zRANSAC() identifies a model parameter \a q from the given samples \a sample based on the model-fitting
 * function \a fit_fp and the error function \a error_fp. \a util is a utility pointer for computations of
 * the functions. \a sample is not modified.
 * \a fit_fp( q, s, util ) should be a function that fits \a q to the samples \a s given as a set of vectors.
 * \a error_fp( q, s, util ) should return the error between the true value and an estimate value from the
 * model \a q and a sample \a s.
 * \a ns is the number of samples for a one-shot model guessing.
 * \a nt is the number of trials to find a candidate of the best parameter.
 * \a th is a threshold to distinguish inliers and outliers with respect to the current guess.
 *
 * zRANSACSaveInlier() works in the same way with zRANSAC() except that it adds the candidate samples of
 * inliers to a set of vectors \a inlier by zVecDataAdd(). If \a inlier is created by
 * zVecDataInitAddrList(), it refers to the vectors in \a sample.
 *
 * zRANSACAuto() and zRANSACSaveInlierAuto() automatically set parameters for RANSAC from the rate of
 * outliers \a rate and the level of noises \a nl. Their arguments have the same meanings with zRANSAC()
 * and zRANSACSaveInlier(), respectively.
 * \return
 * These functions return a pointer \a q. If \a sample has fewer samples than \a ns, they fail to
 * allocate memory for internal computations, or zRANSACSaveInlier() and zRANSACSaveInlierAuto() fail
 * to add a sample to \a inlier, the null pointer is returned.
 */
__ZM_EXPORT zVec zRANSAC(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th);
__ZM_EXPORT zVec zRANSACSaveInlier(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th, zVecData *inlier);
__ZM_EXPORT zVec zRANSACAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl);
__ZM_EXPORT zVec zRANSACSaveInlierAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl, zVecData *inlier);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace mva {
inline zVec ransac(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th){ return zRANSAC( q, sample, fit_fp, error_fp, util, ns, nt, th ); }
inline zVec ransac(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, int ns, int nt, double th, zVecData *inlier){ return zRANSACSaveInlier( q, sample, fit_fp, error_fp, util, ns, nt, th, inlier ); }
inline zVec ransacAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl){ return zRANSACAuto( q, sample, fit_fp, error_fp, util, rate, nl ); }
inline zVec ransacAuto(zVec q, zVecData *sample, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), void *util, double rate, double nl, zVecData *inlier){ return zRANSACSaveInlierAuto( q, sample, fit_fp, error_fp, util, rate, nl, inlier ); }
} } /* namespace zm::mva */
#endif /* __cplusplus */

#endif /* __ZM_MVA_RANSAC_H__ */
