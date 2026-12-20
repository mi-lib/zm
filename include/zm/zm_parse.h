/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 */
/*! \file zm_parse.h
 * \brief parser of mathematical expressions.
 * \author Zhidao
 */

#ifndef __ZM_PARSE_H__
#define __ZM_PARSE_H__

#include <zm/zm_misc.h>

/* ********************************************************** */
/*! \struct zMathParserVar
 * \brief variable of a mathematical expression.
 *//* ******************************************************* */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zMathParserVar ){
  Z_NAMED_CLASS;    /*!< \brief name of the variable */
  double val;       /*!< \brief value */
  bool is_defined;  /*!< \brief true if a value has been given */
};
ZEDA_DEF_LIST_CLASS( zMathParserVarList, zMathParserVarListCell, zMathParserVar );

/* ********************************************************** */
/*! \struct zMathParserFunc
 * \brief function of a mathematical expression.
 *//* ******************************************************* */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zMathParserFunc ){
  Z_NAMED_CLASS;            /*!< \brief name of the function */
  int argc;                 /*!< \brief number of arguments */
  double (* f)(double*);    /*!< \brief function that takes an array of arguments */
};
ZEDA_DEF_LIST_CLASS( zMathParserFuncList, zMathParserFuncListCell, zMathParserFunc );

/* node of a syntax tree, defined in zm_parse.c */
ZDECL_STRUCT( zMathParserNode );

/* ********************************************************** */
/*! \struct zMathParser
 * \brief parser of mathematical expressions.
 *
 * An expression consists of numbers, variables, function calls, operators and brackets.
 * Operators are listed below in the ascending order of precedence.
 *  - ; : sequence of expressions (left-associative), which returns the value of the right
 *  - , : comma operator (left-associative), which returns the value of the right as in C
 *  - = : assignment to a variable (right-associative), which returns the assigned value
 *  - + - : addition and subtraction (left-associative)
 *  - * / % : multiplication, division and remainder (left-associative), where : is a synonym of /
 *  - + - : unary plus and minus (prefix)
 *  - ^ : power (right-associative), so that -2^2 = -4 and 2^3^2 = 512
 *  - ! : factorial (postfix), defined for non-negative integers
 *
 * Operands are evaluated from left to right. Round, curly and square brackets ( ), { } and [ ]
 * group a part of an expression in the same way, and have to be paired with the same kind.
 * A function is called by its name followed by arguments separated by commas in round brackets,
 * e.g., f(1,2). An argument is grouped by brackets to use the comma operator in it, e.g.,
 * f((1,2)) calls f with one argument 2.
 *
 * The built-in constants are pi and e, which cannot be assigned. The built-in functions with
 * one argument are sin, cos, tan, cot, asin, acos, atan, acot, sinh, cosh, tanh, coth, exp,
 * log (common logarithm), ln (natural logarithm), abs, sqrt, deg (radian to degree) and rad
 * (degree to radian).
 *
 * Names of variables and functions consist of alphabets, digits and underscores, and begin with
 * an alphabet or an underscore. Brackets, unary operators and right-associative operators can
 * be nested up to ZM_MATH_PARSER_MAX_NEST levels. The depth of the syntax tree is limited to
 * ZM_MATH_PARSER_MAX_TREE_DEPTH, e.g., a sum of n terms makes a tree as deep as n, while
 * sequences separated by ; or , do not make the tree deeper.
 *//* ******************************************************* */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zMathParser ){
  zMathParserNode *tree;         /*!< \brief syntax tree of the parsed expression */
  zMathParserVarList varlist;    /*!< \brief list of variables */
  zMathParserFuncList funclist;  /*!< \brief list of user functions */
#ifdef __cplusplus
  zMathParser();
  zMathParser(const zMathParser &) = delete;
  zMathParser &operator=(const zMathParser &) = delete;
  ~zMathParser();
  bool parse(const char *str);
  bool eval(double *val);
  bool setVar(const char *name, double val);
  bool getVar(const char *name, double *val) const;
  bool addFunc(const char *name, int argc, double (* f)(double*));
  void treeFPrint(FILE *fp) const;
#endif /* __cplusplus */
};

/*! \brief maximum depth of nesting of a mathematical expression. */
#define ZM_MATH_PARSER_MAX_NEST 256
/*! \brief maximum depth of the syntax tree of a mathematical expression. */
#define ZM_MATH_PARSER_MAX_TREE_DEPTH 256

__BEGIN_DECLS

/*! \brief initialize and destroy a parser of mathematical expressions.
 *
 * zMathParserInit() initializes a parser of mathematical expressions \a parser, which has no
 * expression, no variable and no user function.
 *
 * zMathParserDestroy() destroys \a parser, namely, frees the syntax tree, the variables and the
 * user functions.
 */
__ZM_EXPORT void zMathParserInit(zMathParser *parser);
__ZM_EXPORT void zMathParserDestroy(zMathParser *parser);

/*! \brief parse a mathematical expression.
 *
 * zMathParserParse() parses a mathematical expression \a str and stores the syntax tree in
 * \a parser, where the previous one is discarded. It also checks if every function is defined
 * with the number of arguments and no constant is assigned. Variables that appear in \a str
 * for the first time are added to \a parser without values, which have to be given by
 * zMathParserSetVar() or an assignment in the expression before they are referred.
 * Since functions are checked here, user functions have to be added by zMathParserAddFunc()
 * in advance.
 * \return
 * zMathParserParse() returns the true value if it succeeds to parse \a str. If \a str has a
 * syntax error, too deep nesting or syntax tree, an undefined function, a wrong number of
 * arguments or an assignment to a constant, or it fails to allocate memory, the false value is
 * returned, where \a parser has no expression.
 */
__ZM_EXPORT bool zMathParserParse(zMathParser *parser, const char *str);

/*! \brief evaluate a mathematical expression.
 *
 * zMathParserEval() evaluates the expression parsed by zMathParserParse() and stores the value
 * where \a val points. The expression can be evaluated repeatedly, e.g., after values of
 * variables are changed. Assignments in the expression change the values of variables.
 * Arithmetic follows IEEE 754, e.g., 1/0 is infinity and 0/0 is not a number.
 * \return
 * zMathParserEval() returns the true value if it succeeds. If \a parser has no expression, an
 * undefined variable is referred or a factorial of a negative or non-integer number is
 * computed, the false value is returned.
 */
__ZM_EXPORT bool zMathParserEval(zMathParser *parser, double *val);

/*! \brief set and get a value of a variable.
 *
 * zMathParserSetVar() sets a value \a val of a variable \a name of \a parser. If the variable
 * does not exist, it is added to \a parser.
 *
 * zMathParserGetVar() gets the value of a variable or a constant \a name of \a parser, and
 * stores it where \a val points.
 * \return
 * zMathParserSetVar() returns the false value if \a name is not a valid name or the name of a
 * constant, or it fails to allocate memory. Otherwise, the true value is returned.
 *
 * zMathParserGetVar() returns the false value if \a name is neither a variable nor a constant
 * or the variable has no value. Otherwise, the true value is returned.
 */
__ZM_EXPORT bool zMathParserSetVar(zMathParser *parser, const char *name, double val);
__ZM_EXPORT bool zMathParserGetVar(const zMathParser *parser, const char *name, double *val);

/*! \brief add a user function to a parser of mathematical expressions.
 *
 * zMathParserAddFunc() adds a function \a f named \a name with \a argc arguments to \a parser.
 * \a f receives an array of \a argc arguments and returns the value. If a user function of
 * the same name exists, it is replaced, which also applies to the expression already parsed.
 * \return
 * zMathParserAddFunc() returns the false value if \a name is not a valid name or the name of a
 * built-in function, \a argc is negative, \a f is the null pointer, the number of arguments
 * differs from that of the function to be replaced, or it fails to allocate memory. Otherwise,
 * the true value is returned.
 */
__ZM_EXPORT bool zMathParserAddFunc(zMathParser *parser, const char *name, int argc, double (* f)(double*));

/*! \brief print the syntax tree of a mathematical expression.
 *
 * zMathParserTreeFPrint() prints the syntax tree of the expression parsed by \a parser to the
 * file \a fp, e.g., 1+abs(-x) for x = 2 is printed as follows.
 * \verbatim
   +
   |-- 1
   `-- abs()
       `-- -(neg)
           `-- x = 2
   \endverbatim
 * Variables without values are printed with "(undefined)". Nothing is printed if \a parser
 * has no expression.
 */
__ZM_EXPORT void zMathParserTreeFPrint(FILE *fp, const zMathParser *parser);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zMathParser::zMathParser(){ zMathParserInit( this ); }
inline zMathParser::~zMathParser(){ zMathParserDestroy( this ); }
inline bool zMathParser::parse(const char *str){ return zMathParserParse( this, str ); }
inline bool zMathParser::eval(double *val){ return zMathParserEval( this, val ); }
inline bool zMathParser::setVar(const char *name, double val){ return zMathParserSetVar( this, name, val ); }
inline bool zMathParser::getVar(const char *name, double *val) const { return zMathParserGetVar( this, name, val ); }
inline bool zMathParser::addFunc(const char *name, int argc, double (* f)(double*)){ return zMathParserAddFunc( this, name, argc, f ); }
inline void zMathParser::treeFPrint(FILE *fp) const { zMathParserTreeFPrint( fp, this ); }
#endif /* __cplusplus */

#endif /* __ZM_PARSE_H__ */
