/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_lp_megiddodyer - optimization tools: linear programming based on Megiddo-Dyer algorithm.
 */

#ifndef __ZM_OPT_LP_MEGIDDO_DYER_H__
#define __ZM_OPT_LP_MEGIDDO_DYER_H__

/* NOTE: never include this header file in user programs. */

/*! \struct zLPMegiddoDyerConstraint
 * \brief linear inequality constraint: a1 x1 + a2 x2 <= b
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zLPMegiddoDyerConstraint ){
  double a1;
  double a2;
  double b;
};

/*! \struct zLPMegiddoDyerConstraintList
 * \brief list of inequality constraints.
 */
ZEDA_DEF_LIST_CLASS( zLPMegiddoDyerConstraintList, zLPMegiddoDyerConstraintListCell, zLPMegiddoDyerConstraint );

/*! \struct zLPMegiddoDyer
 * \brief a linear programming problem solver by Megiddo-Dyer algorithm.
 *
 * It solves a linear programming problem with two variables (x1,x2) in the following form:
 *  min_(x1,x2) { c1 x1 + c2 x2 | ak1 x1 + ak2 x2 <= bk (k=1,...,N) }
 * A typicall flow to define and solve a linear programming problem is as follows:
 *  zLPMegiddoDyerInit( &lp );
 *  zLPMegiddoDyerSetCostCoefficient( &lp, c1, c2 );
 *  zLPMegiddoDyerAddConstraint( &lp, a1, a2, b );
 *  ...
 *  zLPMegiddoDyerSolve( &lp, &x1, &x2, &cost );
 *  zLPMegiddoDyerDestroy( &lp );
 * The coefficients of the cost function and the constraints can be given in any order.
 * zLPMegiddoDyerSolve() and zLPMegiddoDyerSolveDirect() do not modify the problem, so that constraints can
 * be added to the problem, or the coefficients of the cost function can be changed, to be solved again.
 *
 * In C++, zLPMegiddoDyer() initializes a problem, and zLPMegiddoDyer(c1, c2) also sets the coefficients
 * of the cost function, which throws std::invalid_argument if \a c2 is zero. The destructor destroys
 * the problem. Neither the copy constructor nor the move constructor is available. The methods
 * correspond to the functions in the same way with the above flow:
 *  zLPMegiddoDyer lp( c1, c2 );
 *  lp.addConstraint( a1, a2, b );
 *  ...
 *  lp.solve( &x1, &x2, &cost );
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zLPMegiddoDyer ){
  double cost_c1; /*!< \brief a coefficient of the first variable of cost function */
  double cost_c2; /*!< \brief a coefficient of the second variable of cost function */
  double x_min;   /*!< \brief minimum bound of the first variable */
  double x_max;   /*!< \brief maximum bound of the first variable */
  zLPMegiddoDyerConstraintList clist; /*!< \brief list of constraints */
#ifdef __cplusplus
  zLPMegiddoDyer();
  zLPMegiddoDyer(double c1, double c2);
  zLPMegiddoDyer(const zLPMegiddoDyer &) = delete;
  zLPMegiddoDyer &operator=(const zLPMegiddoDyer &) = delete;
  ~zLPMegiddoDyer();
  void destroy();
  bool setCostCoefficient(double c1, double c2);
  bool addConstraint(double a1, double a2, double b);
  bool solve(double *x1, double *x2, double *cost=NULL) const;
  bool solveDirect(double *x1, double *x2, double *cost=NULL) const;
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief initialize properties for Megiddo-Dyer algorithm. */
__ZM_EXPORT void zLPMegiddoDyerInit(zLPMegiddoDyer *lp);

/*! \brief destroy properties for Megiddo-Dyer algorithm, and initialize them. */
__ZM_EXPORT void zLPMegiddoDyerDestroy(zLPMegiddoDyer *lp);

/*! \brief set coefficients of cost function for Megiddo-Dyer algorithm.
 * If \a c2 is zero, the coefficients are not set, and the false value is returned. */
__ZM_EXPORT bool zLPMegiddoDyerSetCostCoefficient(zLPMegiddoDyer *lp, double c1, double c2);

/*! \brief add a linear inequality constraint to a linear programming problem to be solved by Megiddo-Dyer algorithm.
 * A constraint only on the first variable (\a a2 = 0) narrows the bounds of the first variable at once, and
 * the false value is returned if the bounds become empty. */
__ZM_EXPORT bool zLPMegiddoDyerAddConstraint(zLPMegiddoDyer *lp, double a1, double a2, double b);

/*! \brief solve a linear programming problem by Megiddo-Dyer algorithm. */
__ZM_EXPORT bool zLPMegiddoDyerSolve(const zLPMegiddoDyer *lp, double *x1, double *x2, double *cost);

/*! \brief solve a linear programming problem directly by checking all intersections of boundaries of linear inequality constraints. */
__ZM_EXPORT bool zLPMegiddoDyerSolveDirect(const zLPMegiddoDyer *lp, double *x1, double *x2, double *cost);

#if DEBUG == 1
/*! \brief read a linear programming problem from file for Megiddo-Dyer algorithm. */
__ZM_EXPORT zLPMegiddoDyer *zLPMegiddoDyerReadFile(zLPMegiddoDyer *lp, const char *filename);
/*! \brief write a linear programming problem to a file for Megiddo-Dyer algorithm. */
__ZM_EXPORT zLPMegiddoDyer *zLPMegiddoDyerWriteFile(zLPMegiddoDyer *lp, const char *filename);
/*! \brief write a linear programming problem to a file in an ASCII format for Megiddo-Dyer algorithm. */
__ZM_EXPORT zLPMegiddoDyer *zLPMegiddoDyerWriteFileASCII(zLPMegiddoDyer *lp, const char *filename);
#endif /* DEBUG */

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zLPMegiddoDyer::zLPMegiddoDyer(){ zLPMegiddoDyerInit( this ); }
inline zLPMegiddoDyer::zLPMegiddoDyer(double c1, double c2) : zLPMegiddoDyer(){
  if( !zLPMegiddoDyerSetCostCoefficient( this, c1, c2 ) ) throw std::invalid_argument( "zLPMegiddoDyer: invalid cost function" );
}
inline zLPMegiddoDyer::~zLPMegiddoDyer(){ zLPMegiddoDyerDestroy( this ); }
inline void zLPMegiddoDyer::destroy(){ zLPMegiddoDyerDestroy( this ); }
inline bool zLPMegiddoDyer::setCostCoefficient(double c1, double c2){ return zLPMegiddoDyerSetCostCoefficient( this, c1, c2 ); }
inline bool zLPMegiddoDyer::addConstraint(double a1, double a2, double b){ return zLPMegiddoDyerAddConstraint( this, a1, a2, b ); }
inline bool zLPMegiddoDyer::solve(double *x1, double *x2, double *cost) const { return zLPMegiddoDyerSolve( this, x1, x2, cost ); }
inline bool zLPMegiddoDyer::solveDirect(double *x1, double *x2, double *cost) const { return zLPMegiddoDyerSolveDirect( this, x1, x2, cost ); }
#endif /* __cplusplus */

#endif /* __ZM_OPT_LP_MEGIDDO_DYER_H__ */
