/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_mat_eq.h
 * \brief matrix equations: Lyapunov equation and algebraic Riccati equation.
 * \author Zhidao
 */

#ifndef __ZM_MAT_EQ_H__
#define __ZM_MAT_EQ_H__

#include <zm/zm_mat_eig.h>

__BEGIN_DECLS

/*! \brief Lyapunov equation solver by Kronecker product.
 *
 * zLyapunovSolveKronecker() solves Lyapunov equation which forms:
 *  X A + A^T X = B
 * where A, B and X are square matrices of the same size.
 * \a a, \a b and \a ans correspond to A, B and X, respectively.
 * The equation is rewritten as a linear equation of n^2 components of X in terms of the Kronecker
 * product, and is solved by zLESolveGaussDST(). It needs O(n^6) operations and O(n^4) memory for
 * n x n matrices.
 * \return
 * zLyapunovSolveKronecker() returns the pointer to \a ans if succeeds.
 * The null pointer is returned in the following cases.
 *  1. Any of \a a, \a b and \a ans is not a square matrix.
 *  2. The size of \a a, \a b and \a ans are different from the others.
 *  3. Fails to allocate working memory.
 *  4. The solution is not unique.
 * \sa
 * zLyapunovSolve, zLESolveGaussDST
 */
__ZM_EXPORT zMat zLyapunovSolveKronecker(const zMat a, const zMat b, zMat ans);

/*! \brief Lyapunov equation solver by Bartels-Stewart's method.
 *
 * zLyapunovSolveBS() solves the same Lyapunov equation with zLyapunovSolveKronecker()
 *  X A + A^T X = B
 * by the method proposed in:
 *  R. H. Bartels and G. W. Stewart, Algorithm 432: Solution of the Matrix Equation AX + XB = C,
 *  Communications of the ACM, 15(9):820-826, 1972.
 * A is transformed to a quasi-upper triangular matrix R by the real Schur decomposition A = U R U^T
 * (see zMatDecompSchur()), and the transformed equation Y R + R^T Y = U^T B U is solved for
 * Y = U^T X U by substituting the blocks of Y one by one. It needs O(n^3) operations and O(n^2) memory
 * for n x n matrices.
 * The solution is unique if and only if l_i + l_j is not zero for any pair of eigenvalues l_i and l_j
 * of A, which holds if A is stable.
 * \return
 * zLyapunovSolveBS() returns the pointer to \a ans if it succeeds. The null pointer is returned if
 * any of \a a, \a b and \a ans is not a square matrix, their sizes are different, it fails to allocate
 * working memory, the Schur decomposition does not converge, or the solution is not unique.
 * \sa
 * zLyapunovSolve, zMatDecompSchur
 */
__ZM_EXPORT zMat zLyapunovSolveBS(const zMat a, const zMat b, zMat ans);

/*! \brief the default Lyapunov equation solver.
 *
 * zLyapunovSolve is a pointer to either zLyapunovSolveKronecker() or zLyapunovSolveBS(), which is
 * zLyapunovSolveBS() by default. The solver can be switched by assigning another function with the
 * same interface to it.
 */
__ZM_EXPORT zMat (* zLyapunovSolve)(const zMat a, const zMat b, zMat ans);

/*! \brief residual of algebraic Riccati equation.
 *
 * zRiccatiResidual() computes the residual of the continuous-time algebraic Riccati equation
 *  A^T P + P A - P G P + Q = 0
 * at a symmetric matrix P. \a a, \a g, \a q and \a p correspond to A, G, Q and P, respectively,
 * which are square matrices of the same size. The residual matrix is stored into \a res, unless
 * it is the null pointer.
 * \return
 * zRiccatiResidual() returns the Frobenius norm of the residual matrix. If the sizes of the
 * matrices are inconsistent or it fails to allocate internal working memory, HUGE_VAL is returned.
 */
__ZM_EXPORT double zRiccatiResidual(const zMat a, const zMat g, const zMat q, const zMat p, zMat res);

/*! \brief algebraic Riccati equation solvers.
 *
 * zRiccatiSolveKleinman() and zRiccatiSolveAP() find the stabilizing
 * solution P of the continuous-time algebraic Riccati equation
 *  A^T P + P A - P G P + Q = 0,
 * namely, the symmetric solution that makes A - G P stable. \a a, \a g, \a q and \a p correspond to
 * A, G, Q and P, respectively, which are square matrices of the same size. G and Q have to be
 * symmetric and positive-semidefinite. For the linear quadratic regulator of a system
 *  dx/dt = A x + B u
 * that minimizes the integral of x^T Q x + u^T R u, G = B R^-1 B^T, and the optimal feedback is
 * u = -R^-1 B^T P x.
 *
 * zRiccatiSolveKleinman() solves the equation by Newton's method, namely, it iteratively solves
 * Lyapunov equations
 *  (A - G P_k)^T P_k+1 + P_k+1 (A - G P_k) + P_k G P_k + Q = 0
 * by zLyapunovSolveBS(), proposed in:
 *  D. L. Kleinman, On an Iterative Technique for Riccati Equation Computations, IEEE Transactions
 *  on Automatic Control, 13(1):114-115, 1968.
 * The initial solution, which has to make A - G P_0 stable, is given by Bass' method in the form of:
 *  E. S. Armstrong, An Extension of Bass' Algorithm for Stabilizing Linear Continuous Constant
 *  Systems, IEEE Transactions on Automatic Control, 20(1):153-154, 1975.
 * The pair (A, G) has to be controllable for the initial solution.
 *
 * For zRiccatiSolveKleinman(), the iteration terminates successfully when the norm of the residual
 * (see zRiccatiResidual()) becomes smaller than \a tol relative to the magnitude of the terms
 * ||Q||+2||P A||+||P G P||, where ||*|| is the Frobenius norm. If the residual stops decreasing at a
 * value not smaller than \a tol, or the iteration is repeated more than \a iter times, it fails. When zero is given for \a iter, Z_MAX_ITER_NUM is adopted instead.
 *
 * zRiccatiSolveAP() finds the solution from the eigenvectors of the Hamiltonian matrix
 *  H = [ A  -G   ]
 *      [ -Q -A^T ]
 * proposed in:
 *  S. Arimoto, Linear, Stationary, Optimal Feedback Control Systems, Information and Control,
 *  9(1):79-93, 1966.
 *  J. E. Potter, Matrix Quadratic Solutions, SIAM Journal on Applied Mathematics, 14(3):496-501, 1966.
 * The eigenvectors [ U1^T U2^T ]^T associated with the eigenvalues with negative real parts give
 * P = U2 U1^-1, where the real and imaginary parts of a complex eigenvector are used instead of a pair
 * of complex conjugate eigenvectors. \a tol is ignored, which is only for the uniformity of the
 * interface. \a iter is the maximum number of iterations to find each eigenvalue of H (see zMatEig()).
 * It fails if H has eigenvalues on the imaginary axis, or the eigenvectors are not linearly
 * independent, which might happen if H has multiple eigenvalues.
 * \return
 * zRiccatiSolveKleinman() and zRiccatiSolveAP() return a pointer \a p if they succeed. Otherwise, the null pointer is returned.
 * \sa
 * zRiccatiSolve
 */
__ZM_EXPORT zMat zRiccatiSolveKleinman(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p);
__ZM_EXPORT zMat zRiccatiSolveAP(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p);

/*! \brief the default algebraic Riccati equation solver.
 *
 * zRiccatiSolve is a pointer to either zRiccatiSolveKleinman() or zRiccatiSolveAP(), which is
 * zRiccatiSolveAP() by default. The solver can be switched by assigning another function with the
 * same interface to it.
 */
__ZM_EXPORT zMat (* zRiccatiSolve)(const zMat a, const zMat g, const zMat q, double tol, int iter, zMat p);

__END_DECLS

#endif /* __ZM_MAT_EQ_H__ */
