/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_qp - optimization tools: quadratic programming.
 */

#ifndef __ZM_OPT_QP_H__
#define __ZM_OPT_QP_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief calculation of a quadratic value.
 *
 * zQuadraticValue() calculates a quadratic form value with the matrix \a q, the vector \a c and \a x,
 * namely, 0.5 xT q x + cT x.
 * \return
 * zQuadraticValue() returns the calculated quadratic form value.
 */
__ZM_EXPORT double zQuadraticValue(const zMat q, const zVec c, const zVec x);

/*! \brief convex quadratic programming solver.
 *
 * zQPSolveLemke() and zQPSolveIP() solve a quadratic programming with inequality constraint conditions
 * to find the vector x that minimizes 0.5 x^T \a q x + \a c^T x subject to \a a x >= \a b and x >= 0
 * based on the Lemke method and the interior point method, respectively.
 * \a q must be positive definite.
 *
 * For the both functions, the result is put into \a ans. If \a cost is not the null pointer, the optimum
 * value is stored in it.
 * \note
 * Neither zQPSolveLemke() nor zQPSolveIP() check if \a q is positive-definite. If not, the solution does
 * not make sense.
 * \return
 * zQPSolveLemke() and zQPSolveIP() return the true value if they succeed to get the solution. If a
 * vector/matrix size mismatch, bad memory allocation, non-feasible solution and infinite solution are
 * found, the false value is returned.
 * \sa
 * zLCPSolveLemke, zLCPSolveIP
 */
__ZM_EXPORT bool zQPSolveLemke(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost);
__ZM_EXPORT bool zQPSolveIP(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost);

/*! \brief convex quadratic programming solver by active set method.
 *
 * zQPSolveASM() solves a quadratic programming with inequality constraint conditions to find the vector
 * x that minimizes 0.5 x^T \a q x + \a c^T x subject to \a a x >= \a b based on the active set method.
 * \a q must be positive definite. If both \a a and \a b are the null pointers, it solves the problem
 * without any constraint conditions.
 * An initial feasible solution is found by the simplex method. The problem is transformed with the
 * Cholesky factor of \a q, and the LQ decomposition of the coefficient matrix of the active constraints
 * is updated when a constraint is added or deleted. A constraint linearly dependent on the active
 * constraints is not added. The iteration is regarded as trapped and fails if the minimum cost
 * is not updated more than 5(n+m) times consecutively, where n and m are the numbers of variables and
 * constraints, respectively.
 *
 * The result is put into \a ans. If \a cost is not the null pointer, the optimum value is stored in it.
 * \note
 * zQPSolveASM() is provided mainly for educational purposes. zQPSolveGI() is recommended for practical
 * use, since it is faster and more reliable.
 * \return
 * zQPSolveASM() returns the true value if it succeeds to get the solution. If a vector/matrix size
 * mismatch, bad memory allocation, non-positive-definite \a q or non-feasible solution is found, or
 * the iteration is trapped, it returns the false value.
 * \sa
 * zQPSolveGI
 */
__ZM_EXPORT bool zQPSolveASM(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost);

/*! \brief convex quadratic programming solver by Goldfarb-Idnani's dual method.
 *
 * zQPSolveGI() solves a quadratic programming with inequality constraint conditions to find
 * the vector x that minimizes 0.5 x^T \a q x + \a c^T x subject to \a a x >= \a b based on the dual
 * active set method proposed by D. Goldfarb and A. Idnani (1983).
 * \a q must be positive definite. If both \a a and \a b are the null pointers, it solves the problem
 * without any constraint conditions.
 * It starts from the solution without constraints and adds violated constraints one by one, so that it
 * does not require an initial feasible solution. It is particularly efficient if only a small part of
 * the constraints are active at the solution.
 *
 * The result is put into \a ans. If \a cost is not the null pointer, the optimum value is stored in it.
 * \return
 * zQPSolveGI() returns the true value if it succeeds to get the solution. If a vector/matrix
 * size mismatch, bad memory allocation, non-positive-definite \a q or non-feasible solution is found, or
 * the iteration is trapped, it returns the false value.
 * \sa
 * zQPSolveASM
 */
__ZM_EXPORT bool zQPSolveGI(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost);

/*! \brief quadratic programming solver by conjugate gradient method.
 *
 * zCGSolve() is an implementation of quadratic programming without constraint conditions - finds the
 * vector x that minimizes 0.5 xT q x + cT x.
 * \a q is a positive definite quadratic coefficient matrix.
 * \a c is an offset coefficient vector.
 * \a ans is a vector which the answer is put into.
 * \a iter is the maximum iteration number. Iteration would be done up to \a iter times. When \a iter is
 * zero, ZM_MAX_ITER_NUM defined in zm_misc.h is chosen instead.
 *
 * Before calling the function, \a ans should be set for a proper initial vector. An unsuitable initial
 * value would lead to an illegal solution.
 * \sa
 * zCGSolve() returns the obtained minimum value.
 */
__ZM_EXPORT double zCGSolve(const zMat q, const zVec c, zVec ans, int iter);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline double quadraticValue(const zMat q, const zVec c, const zVec x){ return zQuadraticValue( q, c, x ); }
inline bool qpSolveLemke(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost){ return zQPSolveLemke( q, c, a, b, ans, cost ); }
inline bool qpSolveIP(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost){ return zQPSolveIP( q, c, a, b, ans, cost ); }
inline bool qpSolveASM(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost){ return zQPSolveASM( q, c, a, b, ans, cost ); }
inline bool qpSolveGI(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost){ return zQPSolveGI( q, c, a, b, ans, cost ); }
inline double cgSolve(const zMat q, const zVec c, zVec ans, int iter){ return zCGSolve( q, c, ans, iter ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_QP_H__ */
