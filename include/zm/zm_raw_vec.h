/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_raw_vec - raw vector and matrix : vector.
 */

#ifndef __ZM_RAW_VEC_H__
#define __ZM_RAW_VEC_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief zero a raw vector.
 *
 * zRawVecZero() sets all components of a raw vector \a v for zeros.
 *
 * zRawVecTouchup() replaces all components less than \a tol of a raw vector \a v for zeros.
 *
 * \a size is the size of the vector.
 * \return
 * zRawVecZero() returns a pointer \a v.
 * zRawVecTouchup() returns no value.
 */
#define zRawVecZero(v,size) memset( v, 0, sizeof(double)*(size) )
__ZM_EXPORT void zRawVecTouchup(double *v, int size, double tol);

/*! \brief copy a raw vector.
 *
 * zRawVecCopy() copies a vector \a src to \a dest.
 * \a size is the size of the vectors.
 * \return
 * zRawVecCopy() returns a pointer to \a dest.
 */
#define zRawVecCopy(src,dest,size) memcpy( dest, src, sizeof(double)*(size) )

/*! \brief get/put a part of a raw vector.
 *
 * zRawVecGet() partly copies \a src to \a dest from the \a pos'th component.
 * zRawVecPut() copies \a dest to a part of \a src from the \a pos'th component.
 * For both functions, \a size is the number of components to be copied.
 * \return
 * zRawVecGet() and zRawVecPut() return a pointer to \a dest.
 */
#define zRawVecGet(src,pos,dest,size) zRawVecCopy( (src)+(pos), dest, size )
#define zRawVecPut(dest,pos,src,size) zRawVecCopy( src, (dest)+(pos), size )

/*! \brief create uniform vector, linear space vector and random vector.
 *
 * zRawVecSetAll() sets all components of a raw vector \a v for \a val.
 *
 * zRawVecLinSpace() divides the range \a from-\a to into the values (the number of values is the
 * same with the size of \a v), and sets them as components of \a v.
 * Spaces between the components are equal.
 *
 * zRawVecRand() sets all components of \a v randomly within the range from \a min to \a max.
 *
 * \a size is the size of the raw vector.
 * \return
 * zRawVecSetAll(), zRawVecLinSpace() and zRawVecRand() return no values.
 */
__ZM_EXPORT void zRawVecSetAll(double *v, int size, double val);
__ZM_EXPORT void zRawVecLinSpace(double *v, int size, double from, double to);
__ZM_EXPORT void zRawVecRandUniform(double *v, int size, double min, double max);
__ZM_EXPORT void zRawVecRand(double *v, double *min, double *max, int size);

/*! \brief shift a raw vector by a scalar value.
 *
 * zRawVecShift() shifts all components of a raw vector \a src by a constant scalar value \a shift.
 * \a size is the size of the raw vector.
 * The result is put into \a dest.
 *
 * zRawVecShiftDRC() directly shifts all components of a raw vector \a vec by a constant scalar
 * value \a shift.
 * \return
 * zRawVecShift() and zRawVecShiftDRC() return no value.
 */
__ZM_EXPORT void zRawVecShift(const double *src, int size, double shift, double *dest);
#define zRawVecShiftDRC(vec,size,shift) zRawVecShift( vec, size, shift, vec )

/*! \brief swap raw vector components.
 *
 * zRawVecSwap() swaps \a i1'th value and \a i2'th value of a raw vector \a v.
 * \a size is the size of the raw vector.
 * \return
 * zRawVecSwap() returns a pointer \a v.
 */
__ZM_EXPORT double *zRawVecSwap(double *v, int i1, int i2);

/*! \brief compare two vectors.
 *
 * zRawVecEqual() checks if two raw vectors \a v1 and \a v2 are equal to each other. \a tol is the
 * tolerance to regard two values as the same.
 *
 * zRawVecMatch() checks if two raw vectors \a v1 and \a v2 exactly match with each other.
 *
 * \a size is the sizes of the two raw vectors.
 * \return
 * zRawVecEqual() returns the true value if \a v1 equals to \a v2. Otherwise, it returns the false value.
 * zRawVecMatch() returns the true value if \a v1 exactly matches with \a v2. Otherwise, it returns the
 * false value.
 */
__ZM_EXPORT bool zRawVecEqual(const double *v1, const double *v2, int size, double tol);
__ZM_EXPORT bool zRawVecMatch(const double *v1, const double *v2, int size);

/*! \brief check if a raw vector is tiny.
 *
 * zRawVecIsTol() returns the true value if all components of a raw vector \a v are smaller than
 * \a tol, or the false value, otherwise.
 * zRawVecIsTiny() returns the true value if all components of \a v are smaller than zTOL, which is
 * defined in zm_misc.h, or the false value, otherwise.
 *
 * \a size is the size of the raw vector.
 * \return
 * zRawVecIsTol(), zRawVecIsTiny() return results as boolean values.
 */
__ZM_EXPORT bool zRawVecIsTol(const double *v, int size, double tol);
#define zRawVecIsTiny(v,size)  zRawVecIsTol( v, size, zTOL )

/*! \brief check if a raw vector includes neither NaN nor infinity.
 *
 * zRawVecIsFinite() checks if a raw vector \a v includes neither NaN nor infinity.
 * \a size is the size of the raw vector.
 * \return
 * zRawVecIsFinite() returns the false value if at least one of the components of a raw vector \a v is NaN
 * or infinity (either positive or negative). Otherwise, it returns the true value.
 */
__ZM_EXPORT bool zRawVecIsFinite(const double *v, int size);

/*! \brief basic arithmetics of raw vectors.
 *
 * zRawVecAdd() adds two vectors \a v1 and \a v2.
 * zRawVecSub() subtracts \a v2 from \a v1.
 * zRawVecRev() reverses the sign of \a v1.
 * zRawVecMul() multiplies \a v1 by a scalar value \a k.
 * zRawVecDiv() divides \a v1 by \a k. It multiplies \a v1 by the reciprocal of \a k for speed unless the
 * reciprocal is infinity or a subnormal number, in which case it divides each component by \a k.
 * zRawVecAmp() amplifies \a v1 by another vector \a amp. Namely, each component of \a v1 is multiplied
 * by the corresponding component of \a amp.
 * zRawVecDem() demagnifies \a v1 by another vector \a dem. Namely, each component of \a v1 is divided
 * by the corresponding component of \a dem.
 * zRawVecCat() concatenates \a v1 with \a v2 multiplied by \a k.
 * These functions put the result into \a v.
 *
 * zRawVecAddDRC(), zRawVecSubDRC(), zRawVecRevDRC(), zRawVecMulDRC(), zRawVecDivDRC(), zRawVecAmpDRC(),
 * zRawVecDemDRC() and zRawVecCatDRC() directly modify the vector given as the first argument.
 *
 * zRawVecCats() concatenates \a n vectors directly to \a v. Arguments follow \a n as:
 *   \a k1, \a v1, \a k2, \a v2, ...
 * where \a kx s are scalar values and \a vx s are vectors. Then, the resultant \a v will be:
 *   \a v + \a k1*\a v1 + \a k2*\a v2 + ...
 * zRawVecLS() computes linear summation of vectors.
 * Arguments follow \a n as:
 *   \a k1, \a v1, \a k2, \a v2, ...
 * The resultant \a v will be:
 *   \a k1*\a v1 + \a k2*\a v2 + ...
 *
 * \a size is the size of vector.
 * \return
 * These functions return no value.
 */
__ZM_EXPORT void zRawVecAdd(const double *v1, const double *v2, double *v, int size);
__ZM_EXPORT void zRawVecSub(const double *v1, const double *v2, double *v, int size);
__ZM_EXPORT void zRawVecRev(const double *v1, double *v, int size);
__ZM_EXPORT void zRawVecMul(const double *v1, double k, double *v, int size);
__ZM_EXPORT void zRawVecDiv(const double *v1, double k, double *v, int size);
__ZM_EXPORT void zRawVecAmp(const double *v1, const double *amp, double *v, int size);
__ZM_EXPORT void zRawVecDem(const double *v1, const double *dem, double *v, int size);
__ZM_EXPORT void zRawVecCat(const double *v1, double k, const double *v2, double *v, int size);
__ZM_EXPORT void zRawVecAddDRC(double *v1, const double *v2, int size);
__ZM_EXPORT void zRawVecSubDRC(double *v1, const double *v2, int size);
__ZM_EXPORT void zRawVecRevDRC(double *v, int size);
__ZM_EXPORT void zRawVecMulDRC(double *v, double k, int size);
__ZM_EXPORT void zRawVecDivDRC(double *v, double k, int size);
__ZM_EXPORT void zRawVecAmpDRC(double *v, const double *amp, int size);
__ZM_EXPORT void zRawVecDemDRC(double *v, const double *dem, int size);
__ZM_EXPORT void zRawVecCatDRC(double *v1, double k, const double *v2, int size);
__ZM_EXPORT void zRawVecCats(double *v, int size, int n, ...);
__ZM_EXPORT void zRawVecLinearSum(double *v, int size, int n, ...);

/*! \brief interior division of two raw vectors.
 *
 * zRawVecInterDiv() calculates the interior division of two raw vectors \a v1 and \a v2 with a
 * division ratio \a ratio. The result is put into \a v, i.e. \a v = (1-\a ratio)* \a v1 + \a ratio * \a v2.
 *
 * zRawVecInterDivDRC() replaces a raw vector \a v with the interior division with another \a v2,
 * i.e. \a v = (1-\a ratio)* \a v + \a ratio * \a v2.
 * \return
 * zRawVecInterDiv() and zRawVecInterDivDRC() return no value.
 */
__ZM_EXPORT void zRawVecInterDiv(const double *v1, const double *v2, double ratio, double *v, int size);
__ZM_EXPORT void zRawVecInterDivDRC(double *v, const double *v2, double ratio, int size);

/*! \brief midpoint of two raw vectors.
 *
 * zRawVecMid() calculates the midpoint of two raw vectors \a v1 and \a v2. The result is put into \a v.
 * i.e. \a v = ( \a v1 + \a v2 ) / 2.
 * \return
 * zRawVecMid() does not return any value.
 */
__ZM_EXPORT void zRawVecMid(const double *v1, const double *v2, double *v, int size);

/*! \brief scale a raw vector with two boundary vectors.
 *
 * zRawVecScale() scales a raw vector \a src with the minimum and maximum boundary vectors \a min
 * and \a max, respectively, and puts the result into \a dest. Namely, each component of \a dest is
 * the corresponding component of \a src multipied by the corresponding components of \a max - \a min
 * and offset by that of \a min.
 *
 * zRawVecScaleUniform() uniformly scales a raw vector \a src with the minimum and maximum boundary
 * values \a min and \a max, respectively, and puts the result into \a dest.
 *
 * For both functions, \a size is the size of the vectors.
 * \return
 * zRawVecScale() and zRawVecScaleUniform() do not return any value.
 */
__ZM_EXPORT void zRawVecScale(const double *src, const double *min, const double *max, double *dest, int size);
__ZM_EXPORT void zRawVecScaleUniform(const double *src, double min, double max, double *dest, int size);

/*! \brief inner product of raw vector.
 *
 * \return
 * zRawVecInnerProd() returns the inner product of two raw vectors \a v1 and \a v2.
 * \a size is the size of the vectors.
 */
__ZM_EXPORT double zRawVecInnerProd(const double *v1, const double *v2, int size);

/*! \brief the power of two not greater than the absolute maximum component of a raw vector.
 *
 * zRawVecAbsMaxPow2() finds the power of two 2^(e-1) such that the absolute maximum component of a
 * raw vector \a v divided by it is in [1,2). Since the division by a power of two is exact unless the
 * result is subnormal, it is used to scale a vector or a matrix in order to avoid overflow and underflow.
 * \a size is the size of \a v.
 * \return
 * zRawVecAbsMaxPow2() returns the power of two. If \a v is a zero vector, it returns zero. If \a v
 * has NaN or infinity, it returns NaN or infinity, respectively.
 */
__ZM_EXPORT double zRawVecAbsMaxPow2(const double *v, int size);

/*! \brief scaled sum of squares.
 *
 * zNormScaledAdd() adds the square of a value \a x to a sum of squares, which is represented by
 * \a ssq times the square of \a scale. \a scale is a power of two, by which the absolute values of all
 * the values added so far divided are less than two, so that the squares never overflow nor underflow
 * unless they are negligible. Since the scale is updated by multiplications of powers of two, no
 * rounding error is introduced by the scaling. \a scale and \a ssq have to be initialized for zeros.
 * If NaN or infinity is added, \a scale is set for it, where NaN has priority.
 * zNormScaledSqrt() returns the square root of the sum of squares represented by \a scale and
 * \a ssq, namely, \a scale times the square root of \a ssq, or \a scale itself if it is not finite.
 * They are used to compute norms and distances accurately even if the squared values underflow or
 * overflow.
 * \notes
 * These functions are provided to make the implementations of functions in the library compact. Using
 * them in user programs is not recommended; use those functions instead.
 */
__ZM_EXPORT void zNormScaledAdd(double x, double *scale, double *ssq);
__ZM_EXPORT double zNormScaledSqrt(double scale, double ssq);

/*! \brief normalize a raw vector.
 *
 * zRawVecSqrNorm() returns the squared norm of a raw vector \a v.
 * zRawVecNorm() returns the norm of \a v. Even if the squared norm underflows or overflows, it
 * computes the norm accurately by scaling \a v by a power of two.
 *
 * zRawVecNormalize() normalizes a raw vector \a src, namely, \a src is divided by the norm of itself.
 * The result is put into \a dest.
 * zRawVecNormalizeDRC() directly normalizes \a v.
 * If the norm of \a src is not greater than \a tol, they do not normalize it, regarding it as a zero
 * vector, and set all components of \a dest for zeros. If zero or a negative value is given for \a tol,
 * zTOL is adopted instead. Note that a vector that is theoretically zero but remains non-zero due to
 * rounding errors could be normalized to a meaningless direction, so that \a tol should be chosen
 * relative to the scale of the computation that produced \a src.
 *
 * zRawVecSqrDist() returns the squared distance between \a v1 and \a v2.
 * zRawVecDist() returns the distance between \a v1 and \a v2.
 * zRawVecWSqrNorm() and zRawVecWNorm() return the squared weighted norm and the weighted norm of \a v
 * with the weight vector \a w, namely, sum w_i v_i^2 and its square root, respectively. The components
 * of \a w are supposed to be non-negative.
 * zRawVecNorm(), zRawVecWNorm() and zRawVecDist() compute the values accurately even if the squared
 * values underflow or overflow, by scaling the vectors by powers of two only in such cases.
 *
 * \a size is the size of the vector(s).
 * \return
 * zRawVecSqrNorm(), zRawVecNorm(), zRawVecSqrDist() and zRawVecDist() return the value calculated.
 *
 * zRawVecNormalize() and zRawVecNormalizeDRC() return a pointer to the result, or the null pointer
 * if the norm of the vector is not greater than the tolerance.
 */
__ZM_EXPORT double zRawVecSqrNorm(const double *v, int size);
__ZM_EXPORT double zRawVecNorm(const double *v, int size);
__ZM_EXPORT double zRawVecWSqrNorm(const double *v, const double *w, int size);
__ZM_EXPORT double zRawVecWNorm(const double *v, const double *w, int size);
__ZM_EXPORT double *zRawVecNormalize(const double *src, int size, double tol, double *dest);
#define zRawVecNormalizeDRC(v,size,tol) zRawVecNormalize(v,size,tol,v)
__ZM_EXPORT double zRawVecSqrDist(const double *v1, const double *v2, int size);
__ZM_EXPORT double zRawVecDist(const double *v1, const double *v2, int size);

/*! \brief print a raw vector.
 *
 * zRawVecValueFPrint() prints \a size components of a raw vector \a v to the current position of a
 * file \a fp, each of which is preceded by a space, in the following format:
 *  \a x1 \a x2 \a x3 ... \a xn
 * It does not terminate the line, so that it can be followed by other values in the same line.
 * zRawVecValuePrint() prints \a v out to the standard output in the same format.
 * zRawVecValueNLFPrint() prints \a v to \a fp in the same format, and terminates it by the new line.
 * zRawVecValueNLPrint() prints \a v out to the standard output in the same format with
 * zRawVecValueNLFPrint().
 *
 * zRawVecFPrint() prints a raw vector \a v with the size \a size and the capacity \a capacity to the
 * current position of a file \a fp in the following format:
 *  \a size (\a x1 \a x2 \a x3 ... \a xn )
 * where \a size is followed by /\a capacity if \a capacity is different from \a size. The line is
 * terminated by the new line.
 * zRawVecPrint() prints \a v out to the standard output in the same format.
 * \return
 * These functions return no values.
 */
__ZM_EXPORT void zRawVecValueFPrint(FILE *fp, const double *v, int size);
#define zRawVecValuePrint(v,size) zRawVecValueFPrint( stdout, v, size )
__ZM_EXPORT void zRawVecValueNLFPrint(FILE *fp, const double *v, int size);
#define zRawVecValueNLPrint(v,size) zRawVecValueNLFPrint( stdout, v, size )
__ZM_EXPORT void zRawVecFPrint(FILE *fp, const double *v, int capacity, int size);
#define zRawVecPrint(v,capacity,size) zRawVecFPrint( stdout, v, capacity, size )

__END_DECLS

#endif /* __ZM_RAW_VEC_H__ */
