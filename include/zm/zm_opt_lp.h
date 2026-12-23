/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_lp - optimization tools: linear programming.
 */

#ifndef __ZM_OPT_LP_H__
#define __ZM_OPT_LP_H__

/* NOTE: never include this header file in user programs. */

/*! \brief simplex method tableau. */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zLPTableau ){
  zMat a;    /*!< coefficient matrix */
  zVec b;    /*!< constraint vector */
  zVec c;    /*!< cost vector */
  double d;  /*!< cost */
  zIndex ib; /*!< base index */
  zIndex in; /*!< non-base index */
  zIndex ir; /*!< relevant constraint index */
  /*! \cond */
  zMat _a_org;    /* original coefficient matrix */
  zVec _b_org;    /* original constraint vector */
  zVec _c_org;    /* original cost vector */
  zIndex _ir_org; /* indices of original constraints that are not redundant */
  bool _is_small_pivot; /* true if a small pivot that might spoil the tableau has been chosen */
  /*! \endcond */
};

__BEGIN_DECLS

/*! \brief relative tolerance for reduced costs in simplex method.
 *
 * A reduced cost is regarded as negative if it is less than the negative of this value times
 * (1 + the maximum absolute value of the cost coefficients given to the tableau).
 * In the first stage to find a feasible base, zTOL is used instead of this value.
 */
#define ZM_LP_SIMPLEX_TOL ( 1.0e-10 )

/*! \brief relative tolerance for pivots in simplex method.
 *
 * An element of the tableau is not chosen as a pivot in the ratio test if it is not larger than
 * this value times the maximum absolute value in the column.
 * After the first stage, a constraint is regarded as redundant if the absolute values of the
 * coefficients of all non-base non-artificial variables are not larger than this value times the
 * maximum absolute value of the coefficients of the artificial variables in the row (a row of the
 * inverse of the basis matrix) times that of the initial coefficients of non-artificial variables.
 */
#define ZM_LP_SIMPLEX_PIVOT_TOL ( 1.0e-11 )

/*! \brief relative threshold of pivots to rebuild tableau in simplex method.
 *
 * If a pivot smaller than this value times the maximum absolute value in the column has been chosen,
 * the tableau is rebuilt from the original coefficients at the end of each stage in order to remove
 * accumulated errors, and the iteration is resumed if the solution is not optimal.
 */
#define ZM_LP_SIMPLEX_REBUILD_TOL ( 1.0e-6 )

/*! \brief create initial simplex tableau with slack variables.
 *
 * Each row of \a a and the corresponding component of \a b are divided by a power of two so that the
 * maximum absolute values of the rows are about the same.
 * \a a and \a b are referred to by \a tab until zLPTableauDestroy() is called, so that they must not be
 * modified nor freed before that.
 */
__ZM_EXPORT bool zLPTableauCreate(zLPTableau *tab, const zMat a, const zVec b);
/*! \brief destroy simplex tableau. */
__ZM_EXPORT void zLPTableauDestroy(zLPTableau *tab);
/*! \brief set cost vector of simplex tableau for the second stage.
 *
 * zLPTableauSetC() sets the cost vector \a c for a tableau \a tab. It has to be called after
 * zLPTableauFindFeasibleBase() and before zLPTableauSimplex().
 * \a c is referred to by \a tab until zLPTableauDestroy() is called, so that it must not be modified nor
 * freed before that.
 */
__ZM_EXPORT void zLPTableauSetC(zLPTableau *tab, const zVec c);
/*! \brief simplex method for initialized tableau. */
__ZM_EXPORT bool zLPTableauSimplex(zLPTableau *tab);

/*! \brief the first stage of simplex method to find a feasible base.
 *
 * zLPTableauFindFeasibleBase() applies the simplex method to a tableau \a tab, which has to be
 * initialized for the first stage, and checks if the resulting cost (the sum of artificial variables)
 * is zero within the tolerance relative to the initial sum of the constraint vector, namely,
 * zTOL*(1+|b|), where b is the constraint vector of \a tab.
 * If a feasible base is found, the bases are arranged for the second stage, namely, artificial
 * variables remaining in the bases are replaced by non-artificial variables, or removed together with
 * the constraints if the constraints are redundant (see ZM_LP_SIMPLEX_PIVOT_TOL), and artificial
 * variables are removed from the non-bases.
 * The cost of \a tab is reset for zero.
 * \return
 * zLPTableauFindFeasibleBase() returns the true value if a feasible base is found.
 * Otherwise, the false value is returned with a warning message that tells the reason, namely, the
 * problem is infeasible or the iteration is trapped.
 */
__ZM_EXPORT bool zLPTableauFindFeasibleBase(zLPTableau *tab);

/*! \brief convert linear programming problem from inequality constraint to standard equation form.
 *
 * The standard equation form of linear programming problem is as follows.
 *   \a c^T x -> minimum
 *   subject to \a a x = \a b and x >= 0
 *
 * zLPIneq2Std() converts linear programming problem from the following inequality constraint form:
 *   \a c^T x -> minimum
 *   subject to \a a x <= \a b and x >= 0
 * to the standard equation form, where the set of \a a, \a b and \a c denotes the original inequality
 * form and the set of \a as, \a bs and \a cs does the standard form. Namely:
 *   \a cs^T \a x -> minimum
 *   subject to \a as x = \a bs and x >= 0
 *
 * zLPUnb2Std() converts linear programming problem from the following inequality constraint form with
 * unbounded variables:
 *   \a c^T x -> minimum
 *   subject to \a a x <= \a b
 * to the standard equation form with positive variables.
 * The set of \a as, \a bs and \a cs of this function are also for the following standard form:
 *   \a cs^T x -> minimum
 *   subject to \a as x = \a bs and x >= 0
 * \return
 * zLPIneq2Std() and zLPUnb2Std() return the true value if succeeding. Or, the false value is returned
 * when they fail to allocate working memory, where \a as, \a cs, and \a xs are set for the null pointer.
 */
__ZM_EXPORT bool zLPIneq2Std(const zMat a, const zVec c, const zVec x, zMat *as, zVec *cs, zVec *xs);
__ZM_EXPORT bool zLPUnb2Std(const zMat a, const zVec c, const zVec x, zMat *as, zVec *cs, zVec *xs);

/*! \brief linear programming solver with the simplex method.
 *
 * zLPSolveSimplex() solves a linear programming problem by dual phase simplex method proposed by G. B.
 * Dantzig (1947), which forms:
 *   \a c^T x -> minimum
 *   subject to \a a x = \a b and x >= 0
 * where \a c is a coefficient vector of the cost funtion, \a a and \a b are a coefficient matrix and
 * constant vector to describe the constraints, \a ans is a vector which the answer will be put into,
 * and \a index is an index vector for bases.
 *
 * The axis column and the pivot are chosen by Dantzig's rule, namely, the column with the most negative
 * reduced cost and the row with the smallest ratio. At a degenerated step (with the zero ratio), they
 * are chosen by Bland's rule, namely, the variables with the smallest indices enter and leave the bases,
 * which prevents the iteration from cycling. The iteration is regarded as trapped and fails if the
 * number of iterations exceeds five times the number of columns of the tableau, namely, the number of
 * constraints plus the number of variables.
 *
 * The simplex method was published in the following paper:
 *  G. B. Dantzig, Maximization of a Linear Function of Variables Subject to Linear Inequalities, in
 *  T. C. Koopmans (ed.), Activity Analysis of Production and Allocation, Cowles Commission Monograph,
 *  No. 13, pp. 339--347, John Wiley & Sons, 1951.
 *
 * The result optimum value is stored where \a cost points, unless \a cost is the null pointer.
 * \return
 * zLPSolveSimplex() returns the true value if it succeeds to get optimum (i.e. minimum) cost, or the
 * the false value if there are vector/matrix size mismatch, bad memory allocation, non-feasible solution
 * and infinite solution found, or the iteration is trapped.
 */
__ZM_EXPORT bool zLPSolveSimplex(const zMat a, const zVec b, const zVec c, zVec ans, double *cost);

/*! \brief find a feasible base under Ax=b and x>=0 based on simplex method.
 */
__ZM_EXPORT bool zLPFeasibleBase(const zMat a, const zVec b, zVec base);

/*! \brief linear programming solver based on primal-dual interior-point method.
 *
 * zLPSolvePDIP_PC() solves a linear programming problem which forms:
 *   \a c^T x -> minimum
 *   subject to \a a x = \a b and x >= 0
 * where \a c is a coefficient vector of the cost funtion, \a a and \a b are a coefficient matrix and
 * constant vector to describe the constraints, and \a ans is a vector which the answer will be put into.
 * Note that all constraints are equations. Programmers have to add slack variables in order to cope with
 * inequality constraints.
 * The result minimum cost value is put where \a cost points unless it is not the null pointer.
 *
 * zLPSolvePDIP_PC() is based on primal-dual interior-point method with Mehrotra s predictor-corrector
 * (S. Mehrotra, 1992). The initial point is also found by Mehrotra's heuristic. The problem is normalized
 * so that the norms of \a b and \a c are one, and the iteration is regarded as converged if the norms of
 * the residuals of the constraints and the dual constraints, and the duality gap relative to the product
 * of the norms of \a c and \a x are not greater than zTOL. Linearly dependent constraints are allowed.
 * \return
 * zLPSolvePDIP_PC() returns the true value if it succeeds to obtain the minimum value. Or, the false
 * value is returned when it fails to allocate enough working memory, finds size mismatch of \a a, \a b,
 * \a c and \a x, or fails to converge. The last includes the cases that the problem is infeasible or
 * unbounded and that the problem is so ill-conditioned (e.g., some constraints are nearly but not exactly
 * dependent) that the accuracy is not attained, where \a x is the last iterate.
 */
__ZM_EXPORT bool zLPSolvePDIP_PC(const zMat a, const zVec b, const zVec c, zVec x, double *cost);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline bool lpIneq2Std(const zMat a, const zVec c, const zVec x, zMat *as, zVec *cs, zVec *xs){ return zLPIneq2Std( a, c, x, as, cs, xs ); }
inline bool lpUnb2Std(const zMat a, const zVec c, const zVec x, zMat *as, zVec *cs, zVec *xs){ return zLPUnb2Std( a, c, x, as, cs, xs ); }
inline bool lpSolveSimplex(const zMat a, const zVec b, const zVec c, zVec ans, double *cost){ return zLPSolveSimplex( a, b, c, ans, cost ); }
inline bool lpFeasibleBase(const zMat a, const zVec b, zVec base){ return zLPFeasibleBase( a, b, base ); }
inline bool lpSolvePDIP_PC(const zMat a, const zVec b, const zVec c, zVec x, double *cost){ return zLPSolvePDIP_PC( a, b, c, x, cost ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_LP_H__ */
