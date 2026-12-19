/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_parse - parser of mathematical expressions.
 *
 * An expression is parsed by top-down operator precedence (V. R. Pratt, Top Down Operator
 * Precedence, Proceedings of the 1st Annual ACM SIGACT-SIGPLAN Symposium on Principles of
 * Programming Languages, pp. 41-51, 1973) into a syntax tree, the names in which are then linked
 * to variables, constants and functions. The tree is evaluated by traversing it.
 */

#include <zm/zm_parse.h>

/* ********************************************************** */
/* operators
 * ********************************************************** */

typedef enum{
  ZM_MATH_PARSER_OP_SEQ,
  ZM_MATH_PARSER_OP_COMMA,
  ZM_MATH_PARSER_OP_LET,
  ZM_MATH_PARSER_OP_ADD,
  ZM_MATH_PARSER_OP_SUB,
  ZM_MATH_PARSER_OP_MUL,
  ZM_MATH_PARSER_OP_DIV,
  ZM_MATH_PARSER_OP_MOD,
  ZM_MATH_PARSER_OP_POW,
  ZM_MATH_PARSER_OP_FCT,
  ZM_MATH_PARSER_OP_POS,
  ZM_MATH_PARSER_OP_NEG
} _zMathParserOpID;

typedef struct{
  char c;              /* character in expressions */
  _zMathParserOpID id;
  const char *label;   /* label in the syntax tree */
  int lbp;             /* binding power to the left operand */
  int rbp;             /* binding power to the right operand (zero for postfix operators) */
} _zMathParserOp;

/* binding powers; a right-associative operator has rbp = lbp - 1. */
static const _zMathParserOp _zm_math_parser_op[] = {
  { ';', ZM_MATH_PARSER_OP_SEQ,   ";",  10, 10 },
  { ',', ZM_MATH_PARSER_OP_COMMA, ",",  20, 20 },
  { '=', ZM_MATH_PARSER_OP_LET,   "=",  30, 29 },
  { '+', ZM_MATH_PARSER_OP_ADD,   "+",  40, 40 },
  { '-', ZM_MATH_PARSER_OP_SUB,   "-",  40, 40 },
  { '*', ZM_MATH_PARSER_OP_MUL,   "*",  50, 50 },
  { '/', ZM_MATH_PARSER_OP_DIV,   "/",  50, 50 },
  { ':', ZM_MATH_PARSER_OP_DIV,   ":",  50, 50 },
  { '%', ZM_MATH_PARSER_OP_MOD,   "%",  50, 50 },
  { '^', ZM_MATH_PARSER_OP_POW,   "^",  70, 69 },
  { '!', ZM_MATH_PARSER_OP_FCT,   "!",  80,  0 },
  { '\0', ZM_MATH_PARSER_OP_SEQ, NULL,   0,  0 },
};

/* prefix operators */
#define ZM_MATH_PARSER_PREFIX_BP 60
static const _zMathParserOp _zm_math_parser_op_pos = { '+', ZM_MATH_PARSER_OP_POS, "+(pos)", 0, ZM_MATH_PARSER_PREFIX_BP };
static const _zMathParserOp _zm_math_parser_op_neg = { '-', ZM_MATH_PARSER_OP_NEG, "-(neg)", 0, ZM_MATH_PARSER_PREFIX_BP };

/* binding power of the comma operator, above which arguments of a function are parsed. */
#define ZM_MATH_PARSER_COMMA_BP 20

static const _zMathParserOp *_zMathParserOpFind(char c)
{
  const _zMathParserOp *op;

  for( op=_zm_math_parser_op; op->label; op++ )
    if( op->c == c ) return op;
  return NULL;
}

/* ********************************************************** */
/* built-in constants and functions
 * ********************************************************** */

static const struct{
  const char *name;
  double val;
} _zm_math_parser_const[] = {
  { "pi", 3.14159265358979323846 },
  { "e",  2.71828182845904523536 },
  { NULL, 0 },
};

static const double *_zMathParserConstFind(const char *name)
{
  int i;

  for( i=0; _zm_math_parser_const[i].name; i++ )
    if( strcmp( _zm_math_parser_const[i].name, name ) == 0 ) return &_zm_math_parser_const[i].val;
  return NULL;
}

static double _zMathParserSin(double *a){ return sin( a[0] ); }
static double _zMathParserCos(double *a){ return cos( a[0] ); }
static double _zMathParserTan(double *a){ return tan( a[0] ); }
static double _zMathParserCot(double *a){ return 1.0 / tan( a[0] ); }
static double _zMathParserAsin(double *a){ return asin( a[0] ); }
static double _zMathParserAcos(double *a){ return acos( a[0] ); }
static double _zMathParserAtan(double *a){ return atan( a[0] ); }
static double _zMathParserAcot(double *a){ return atan( 1.0 / a[0] ); }
static double _zMathParserSinh(double *a){ return sinh( a[0] ); }
static double _zMathParserCosh(double *a){ return cosh( a[0] ); }
static double _zMathParserTanh(double *a){ return tanh( a[0] ); }
static double _zMathParserCoth(double *a){ return 1.0 / tanh( a[0] ); }
static double _zMathParserExp(double *a){ return exp( a[0] ); }
static double _zMathParserLog(double *a){ return log10( a[0] ); }
static double _zMathParserLn(double *a){ return log( a[0] ); }
static double _zMathParserAbs(double *a){ return fabs( a[0] ); }
static double _zMathParserSqrt(double *a){ return sqrt( a[0] ); }
static double _zMathParserDeg(double *a){ return zRad2Deg( a[0] ); }
static double _zMathParserRad(double *a){ return zDeg2Rad( a[0] ); }

static const zMathParserFunc _zm_math_parser_func[] = {
  { (char *)"sin",  1, _zMathParserSin },
  { (char *)"cos",  1, _zMathParserCos },
  { (char *)"tan",  1, _zMathParserTan },
  { (char *)"cot",  1, _zMathParserCot },
  { (char *)"asin", 1, _zMathParserAsin },
  { (char *)"acos", 1, _zMathParserAcos },
  { (char *)"atan", 1, _zMathParserAtan },
  { (char *)"acot", 1, _zMathParserAcot },
  { (char *)"sinh", 1, _zMathParserSinh },
  { (char *)"cosh", 1, _zMathParserCosh },
  { (char *)"tanh", 1, _zMathParserTanh },
  { (char *)"coth", 1, _zMathParserCoth },
  { (char *)"exp",  1, _zMathParserExp },
  { (char *)"log",  1, _zMathParserLog },
  { (char *)"ln",   1, _zMathParserLn },
  { (char *)"abs",  1, _zMathParserAbs },
  { (char *)"sqrt", 1, _zMathParserSqrt },
  { (char *)"deg",  1, _zMathParserDeg },
  { (char *)"rad",  1, _zMathParserRad },
  { NULL, 0, NULL },
};

static const zMathParserFunc *_zMathParserBuiltinFuncFind(const char *name)
{
  const zMathParserFunc *func;

  for( func=_zm_math_parser_func; func->name; func++ )
    if( strcmp( func->name, name ) == 0 ) return func;
  return NULL;
}

/* check if a string is a valid name of a variable or a function. */
static bool _zMathParserNameIsValid(const char *name)
{
  if( !name || !( isalpha( (unsigned char)*name ) || *name == '_' ) ) return false;
  for( name++; *name; name++ )
    if( !( isalnum( (unsigned char)*name ) || *name == '_' ) ) return false;
  return true;
}

/* ********************************************************** */
/* variables and user functions
 * ********************************************************** */

static zMathParserVar *_zMathParserVarFind(const zMathParserVarList *list, const char *name)
{
  zMathParserVarListCell *cp;

  zListForEach( (zMathParserVarList *)list, cp )
    if( strcmp( zName(&cp->data), name ) == 0 ) return &cp->data;
  return NULL;
}

/* find a variable, or add a variable without a value if not found. */
static zMathParserVar *_zMathParserVarReg(zMathParserVarList *list, const char *name)
{
  zMathParserVarListCell *cp;
  zMathParserVar *var;

  if( ( var = _zMathParserVarFind( list, name ) ) ) return var;
  if( !( cp = zAlloc( zMathParserVarListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  if( !zNameSet( &cp->data, name ) ){
    ZALLOCERROR();
    zFree( cp );
    return NULL;
  }
  cp->data.val = 0;
  cp->data.is_defined = false;
  zListInsertHead( list, cp );
  return &cp->data;
}

static void _zMathParserVarListDestroy(zMathParserVarList *list)
{
  zMathParserVarListCell *cp;

  while( !zListIsEmpty( list ) ){
    zListDeleteHead( list, &cp );
    zNameFree( &cp->data );
    zFree( cp );
  }
}

static zMathParserFunc *_zMathParserUserFuncFind(const zMathParserFuncList *list, const char *name)
{
  zMathParserFuncListCell *cp;

  zListForEach( (zMathParserFuncList *)list, cp )
    if( strcmp( zName(&cp->data), name ) == 0 ) return &cp->data;
  return NULL;
}

static void _zMathParserFuncListDestroy(zMathParserFuncList *list)
{
  zMathParserFuncListCell *cp;

  while( !zListIsEmpty( list ) ){
    zListDeleteHead( list, &cp );
    zNameFree( &cp->data );
    zFree( cp );
  }
}

/* ********************************************************** */
/* syntax tree
 * ********************************************************** */

typedef enum{
  ZM_MATH_PARSER_NODE_NUM,
  ZM_MATH_PARSER_NODE_CONST,
  ZM_MATH_PARSER_NODE_VAR,
  ZM_MATH_PARSER_NODE_FUNC,
  ZM_MATH_PARSER_NODE_OP
} _zMathParserNodeType;

ZDEF_DECLED_STRUCT( __ZM_CLASS_EXPORT, zMathParserNode ){
  _zMathParserNodeType type;
  int col;                     /* column in the expression (from 1) */
  char *name;                  /* name of a variable, a constant or a function */
  const _zMathParserOp *op;    /* operator */
  union{
    double val;                /* number or constant */
    zMathParserVar *var;       /* linked variable */
    const zMathParserFunc *func; /* linked function */
  } dat;
  int argc;                    /* number of children */
  int argsize;                 /* allocated size of the array of children */
  zMathParserNode **arg;       /* children */
  double *argv;                /* workspace for arguments of a function */
  int depth;                   /* depth of the subtree */
  bool is_grouped;             /* true if enclosed by brackets */
};

static zMathParserNode *_zMathParserNodeAlloc(_zMathParserNodeType type, int col)
{
  zMathParserNode *node;

  if( !( node = zAlloc( zMathParserNode, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  node->type = type;
  node->col = col;
  node->name = NULL;
  node->op = NULL;
  node->dat.val = 0;
  node->argc = node->argsize = 0;
  node->arg = NULL;
  node->argv = NULL;
  node->depth = 1;
  node->is_grouped = false;
  return node;
}

static void _zMathParserNodeFree(zMathParserNode *node)
{
  int i;

  if( !node ) return;
  for( i=0; i<node->argc; i++ )
    _zMathParserNodeFree( node->arg[i] );
  zFree( node->arg );
  zFree( node->argv );
  zFree( node->name );
  zFree( node );
}

/* add a child to a node, which is not freed on failure. */
static bool _zMathParserNodeAddArg(zMathParserNode *node, zMathParserNode *arg)
{
  zMathParserNode **newarg;
  int size;

  if( node->argc >= node->argsize ){
    size = node->argsize == 0 ? 2 : node->argsize * 2;
    if( !( newarg = (zMathParserNode **)realloc( node->arg, sizeof(zMathParserNode*)*size ) ) ){
      ZALLOCERROR();
      return false;
    }
    node->arg = newarg;
    node->argsize = size;
  }
  node->arg[node->argc++] = arg;
  if( arg->depth >= node->depth ) node->depth = arg->depth + 1;
  return true;
}

/* create a node of an operator with operands, which are freed on failure. */
static zMathParserNode *_zMathParserNodeOp(const _zMathParserOp *op, int col, zMathParserNode *arg1, zMathParserNode *arg2)
{
  zMathParserNode *node;

  if( !( node = _zMathParserNodeAlloc( ZM_MATH_PARSER_NODE_OP, col ) ) ){
    _zMathParserNodeFree( arg1 );
    _zMathParserNodeFree( arg2 );
    return NULL;
  }
  node->op = op;
  if( !_zMathParserNodeAddArg( node, arg1 ) ){
    _zMathParserNodeFree( arg1 );
    _zMathParserNodeFree( arg2 );
    _zMathParserNodeFree( node );
    return NULL;
  }
  if( arg2 && !_zMathParserNodeAddArg( node, arg2 ) ){
    _zMathParserNodeFree( arg2 );
    _zMathParserNodeFree( node );
    return NULL;
  }
  return node;
}

/* ********************************************************** */
/* lexical analysis
 * ********************************************************** */

typedef enum{
  ZM_MATH_PARSER_TOKEN_END,
  ZM_MATH_PARSER_TOKEN_NUM,
  ZM_MATH_PARSER_TOKEN_NAME,
  ZM_MATH_PARSER_TOKEN_OP,
  ZM_MATH_PARSER_TOKEN_OPEN,
  ZM_MATH_PARSER_TOKEN_CLOSE,
  ZM_MATH_PARSER_TOKEN_INVALID
} _zMathParserTokenType;

typedef struct{
  const char *str;   /* expression */
  const char *cur;   /* current position */
  /* current token */
  _zMathParserTokenType type;
  const char *head;  /* head of the token */
  size_t len;        /* length of the token */
  double val;        /* value of a number */
  const _zMathParserOp *op; /* operator */
  char bracket;      /* closing bracket paired with an opening bracket, or a closing bracket */
  /* state of parsing */
  int depth;         /* depth of nesting */
  bool error;        /* true if an error was reported */
} _zMathParserLexer;

#define _zMathParserLexerCol(lexer) ( (int)( (lexer)->head - (lexer)->str ) + 1 )

/* report a syntax error at the current token (only the first error is reported). */
static void _zMathParserLexerError(_zMathParserLexer *lexer, const char *msg)
{
  if( lexer->error ) return;
  ZRUNERROR( ZM_ERR_MATH_PARSER_SYNTAX, _zMathParserLexerCol(lexer), msg );
  lexer->error = true;
}

static size_t _zMathParserLexerDigits(const char *s)
{
  size_t n;

  for( n=0; isdigit( (unsigned char)s[n] ); n++ );
  return n;
}

/* read a number without a sign, which is digits with an optional fraction and exponent. */
static bool _zMathParserLexerNum(_zMathParserLexer *lexer)
{
  char buf[BUFSIZ];
  const char *sp;
  size_t n;

  sp = lexer->cur + _zMathParserLexerDigits( lexer->cur );
  if( *sp == '.' ) sp += 1 + _zMathParserLexerDigits( sp + 1 );
  if( *sp == 'e' || *sp == 'E' ){
    n = ( sp[1] == '+' || sp[1] == '-' ) ? 2 : 1;
    if( isdigit( (unsigned char)sp[n] ) )
      sp += n + _zMathParserLexerDigits( sp + n );
  }
  if( ( n = sp - lexer->cur ) >= BUFSIZ ){
    _zMathParserLexerError( lexer, "too long number" );
    return false;
  }
  memcpy( buf, lexer->cur, n );
  buf[n] = '\0';
  lexer->val = strtod( buf, NULL );
  lexer->len = n;
  return true;
}

/* read the next token. */
static void _zMathParserLexerNext(_zMathParserLexer *lexer)
{
  const char *sp;

  while( isspace( (unsigned char)*lexer->cur ) ) lexer->cur++;
  lexer->head = lexer->cur;
  lexer->len = 1;
  if( !*lexer->cur ){
    lexer->type = ZM_MATH_PARSER_TOKEN_END;
    lexer->len = 0;
  } else
  if( isdigit( (unsigned char)*lexer->cur ) ||
      ( *lexer->cur == '.' && isdigit( (unsigned char)lexer->cur[1] ) ) ){
    lexer->type = _zMathParserLexerNum( lexer ) ? ZM_MATH_PARSER_TOKEN_NUM : ZM_MATH_PARSER_TOKEN_INVALID;
  } else
  if( isalpha( (unsigned char)*lexer->cur ) || *lexer->cur == '_' ){
    for( sp=lexer->cur+1; isalnum( (unsigned char)*sp ) || *sp == '_'; sp++ );
    lexer->type = ZM_MATH_PARSER_TOKEN_NAME;
    lexer->len = sp - lexer->cur;
  } else
  if( ( lexer->op = _zMathParserOpFind( *lexer->cur ) ) ){
    lexer->type = ZM_MATH_PARSER_TOKEN_OP;
  } else{
    switch( *lexer->cur ){
    case '(': lexer->type = ZM_MATH_PARSER_TOKEN_OPEN; lexer->bracket = ')'; break;
    case '{': lexer->type = ZM_MATH_PARSER_TOKEN_OPEN; lexer->bracket = '}'; break;
    case '[': lexer->type = ZM_MATH_PARSER_TOKEN_OPEN; lexer->bracket = ']'; break;
    case ')': case '}': case ']':
      lexer->type = ZM_MATH_PARSER_TOKEN_CLOSE; lexer->bracket = *lexer->cur; break;
    default:
      _zMathParserLexerError( lexer, "invalid character" );
      lexer->type = ZM_MATH_PARSER_TOKEN_INVALID;
    }
  }
  lexer->cur += lexer->len;
}

static bool _zMathParserLexerIsOp(const _zMathParserLexer *lexer, _zMathParserOpID id)
{
  return lexer->type == ZM_MATH_PARSER_TOKEN_OP && lexer->op->id == id;
}

/* report an unexpected token. */
static void _zMathParserLexerUnexpected(_zMathParserLexer *lexer)
{
  _zMathParserLexerError( lexer, lexer->type == ZM_MATH_PARSER_TOKEN_END ?
    "unexpected end of expression" : "unexpected token" );
}

/* ********************************************************** */
/* syntax analysis
 * ********************************************************** */

/* check the depth of a syntax tree, which is freed if it is too deep. */
static zMathParserNode *_zMathParserCheckDepth(_zMathParserLexer *lexer, zMathParserNode *node)
{
  if( node && node->depth > ZM_MATH_PARSER_MAX_TREE_DEPTH ){
    _zMathParserLexerError( lexer, "too deep syntax tree" );
    _zMathParserNodeFree( node );
    return NULL;
  }
  return node;
}

static zMathParserNode *_zMathParserExpr(_zMathParserLexer *lexer, int rbp);

/* arguments of a function call, where the current token is the opening bracket. */
static zMathParserNode *_zMathParserCall(_zMathParserLexer *lexer, zMathParserNode *node)
{
  zMathParserNode *arg;

  _zMathParserLexerNext( lexer ); /* skip ( */
  if( lexer->type == ZM_MATH_PARSER_TOKEN_CLOSE && lexer->bracket == ')' ){
    _zMathParserLexerNext( lexer );
    return node;
  }
  while( 1 ){
    if( !( arg = _zMathParserExpr( lexer, ZM_MATH_PARSER_COMMA_BP ) ) ) goto FAILURE;
    if( !_zMathParserNodeAddArg( node, arg ) ){
      _zMathParserNodeFree( arg );
      goto FAILURE;
    }
    if( _zMathParserLexerIsOp( lexer, ZM_MATH_PARSER_OP_COMMA ) ){
      _zMathParserLexerNext( lexer );
      continue;
    }
    if( lexer->type == ZM_MATH_PARSER_TOKEN_CLOSE && lexer->bracket == ')' ) break;
    if( lexer->type == ZM_MATH_PARSER_TOKEN_CLOSE )
      _zMathParserLexerError( lexer, "unmatched bracket" );
    else
      _zMathParserLexerUnexpected( lexer );
    goto FAILURE;
  }
  _zMathParserLexerNext( lexer ); /* skip ) */
  return _zMathParserCheckDepth( lexer, node );

 FAILURE:
  _zMathParserNodeFree( node );
  return NULL;
}

/* an operand, a prefix operator or a bracketed expression at the head of an expression. */
static zMathParserNode *_zMathParserNud(_zMathParserLexer *lexer)
{
  const _zMathParserOp *op;
  zMathParserNode *node;
  int col;
  char bracket;

  col = _zMathParserLexerCol( lexer );
  switch( lexer->type ){
  case ZM_MATH_PARSER_TOKEN_NUM:
    if( !( node = _zMathParserNodeAlloc( ZM_MATH_PARSER_NODE_NUM, col ) ) ) return NULL;
    node->dat.val = lexer->val;
    _zMathParserLexerNext( lexer );
    return node;
  case ZM_MATH_PARSER_TOKEN_NAME:
    if( !( node = _zMathParserNodeAlloc( ZM_MATH_PARSER_NODE_VAR, col ) ) ) return NULL;
    if( !( node->name = zAlloc( char, lexer->len + 1 ) ) ){
      ZALLOCERROR();
      zFree( node );
      return NULL;
    }
    memcpy( node->name, lexer->head, lexer->len );
    node->name[lexer->len] = '\0';
    _zMathParserLexerNext( lexer );
    if( lexer->type == ZM_MATH_PARSER_TOKEN_OPEN && lexer->bracket == ')' ){
      node->type = ZM_MATH_PARSER_NODE_FUNC;
      return _zMathParserCall( lexer, node );
    }
    return node;
  case ZM_MATH_PARSER_TOKEN_OP:
    if( lexer->op->id == ZM_MATH_PARSER_OP_ADD || lexer->op->id == ZM_MATH_PARSER_OP_SUB ){
      op = lexer->op->id == ZM_MATH_PARSER_OP_ADD ? &_zm_math_parser_op_pos : &_zm_math_parser_op_neg;
      _zMathParserLexerNext( lexer );
      if( !( node = _zMathParserExpr( lexer, op->rbp ) ) ) return NULL;
      return _zMathParserCheckDepth( lexer, _zMathParserNodeOp( op, col, node, NULL ) );
    }
    break;
  case ZM_MATH_PARSER_TOKEN_OPEN:
    bracket = lexer->bracket;
    _zMathParserLexerNext( lexer );
    if( !( node = _zMathParserExpr( lexer, 0 ) ) ) return NULL;
    if( lexer->type != ZM_MATH_PARSER_TOKEN_CLOSE || lexer->bracket != bracket ){
      if( lexer->type == ZM_MATH_PARSER_TOKEN_CLOSE )
        _zMathParserLexerError( lexer, "unmatched bracket" );
      else
        _zMathParserLexerUnexpected( lexer );
      _zMathParserNodeFree( node );
      return NULL;
    }
    _zMathParserLexerNext( lexer );
    node->is_grouped = true;
    return node;
  default: ;
  }
  _zMathParserLexerUnexpected( lexer );
  return NULL;
}

/* an infix or a postfix operator following the left operand. */
static zMathParserNode *_zMathParserLed(_zMathParserLexer *lexer, zMathParserNode *left)
{
  const _zMathParserOp *op;
  zMathParserNode *right;
  int col;

  op = lexer->op;
  col = _zMathParserLexerCol( lexer );
  if( op->id == ZM_MATH_PARSER_OP_LET && left->type != ZM_MATH_PARSER_NODE_VAR ){
    _zMathParserLexerError( lexer, "left side of = is not a variable" );
    _zMathParserNodeFree( left );
    return NULL;
  }
  _zMathParserLexerNext( lexer );
  if( op->rbp == 0 ) /* postfix */
    return _zMathParserCheckDepth( lexer, _zMathParserNodeOp( op, col, left, NULL ) );
  if( !( right = _zMathParserExpr( lexer, op->rbp ) ) ){
    _zMathParserNodeFree( left );
    return NULL;
  }
  /* a sequence of ; or , is gathered into one node not to deepen the tree. */
  if( ( op->id == ZM_MATH_PARSER_OP_SEQ || op->id == ZM_MATH_PARSER_OP_COMMA ) &&
      left->type == ZM_MATH_PARSER_NODE_OP && left->op->id == op->id && !left->is_grouped ){
    if( !_zMathParserNodeAddArg( left, right ) ){
      _zMathParserNodeFree( right );
      _zMathParserNodeFree( left );
      return NULL;
    }
    return _zMathParserCheckDepth( lexer, left );
  }
  return _zMathParserCheckDepth( lexer, _zMathParserNodeOp( op, col, left, right ) );
}

/* an expression, which consists of operators binding more tightly than rbp, where the depth of
 * recursion is the depth of nesting of brackets, prefix operators and right-associative operators. */
zMathParserNode *_zMathParserExpr(_zMathParserLexer *lexer, int rbp)
{
  zMathParserNode *node;

  if( ++lexer->depth > ZM_MATH_PARSER_MAX_NEST ){
    _zMathParserLexerError( lexer, "too deep nesting" );
    return NULL;
  }
  node = _zMathParserNud( lexer );
  while( node && lexer->type == ZM_MATH_PARSER_TOKEN_OP && rbp < lexer->op->lbp )
    node = _zMathParserLed( lexer, node );
  lexer->depth--;
  return node;
}

/* ********************************************************** */
/* linking names
 * ********************************************************** */

static bool _zMathParserLink(zMathParser *parser, zMathParserNode *node)
{
  const double *cval;
  int i;

  for( i=0; i<node->argc; i++ )
    if( !_zMathParserLink( parser, node->arg[i] ) ) return false;
  switch( node->type ){
  case ZM_MATH_PARSER_NODE_VAR:
    if( ( cval = _zMathParserConstFind( node->name ) ) ){
      node->type = ZM_MATH_PARSER_NODE_CONST;
      node->dat.val = *cval;
    } else
    if( !( node->dat.var = _zMathParserVarReg( &parser->varlist, node->name ) ) )
      return false;
    break;
  case ZM_MATH_PARSER_NODE_FUNC:
    if( !( node->dat.func = _zMathParserBuiltinFuncFind( node->name ) ) &&
        !( node->dat.func = _zMathParserUserFuncFind( &parser->funclist, node->name ) ) ){
      ZRUNERROR( ZM_ERR_MATH_PARSER_UNKNOWN_FUNC, node->name, node->col );
      return false;
    }
    if( node->dat.func->argc != node->argc ){
      ZRUNERROR( ZM_ERR_MATH_PARSER_ARGC, node->name, node->dat.func->argc, node->argc );
      return false;
    }
    if( node->argc > 0 && !( node->argv = zAlloc( double, node->argc ) ) ){
      ZALLOCERROR();
      return false;
    }
    break;
  case ZM_MATH_PARSER_NODE_OP:
    if( node->op->id == ZM_MATH_PARSER_OP_LET && node->arg[0]->type == ZM_MATH_PARSER_NODE_CONST ){
      ZRUNERROR( ZM_ERR_MATH_PARSER_CONST, node->arg[0]->name );
      return false;
    }
    break;
  default: ;
  }
  return true;
}

/* ********************************************************** */
/* evaluation
 * ********************************************************** */

static bool _zMathParserFactorial(double x, double *val)
{
  if( x < 0 || x != floor( x ) ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_FACTORIAL, x );
    return false;
  }
  *val = x > 170 ? HUGE_VAL : zFactorial( (int)x ); /* 171! exceeds the range of double */
  return true;
}

static bool _zMathParserNodeEval(zMathParserNode *node, double *val)
{
  double a1, a2;
  int i;

  switch( node->type ){
  case ZM_MATH_PARSER_NODE_NUM:
  case ZM_MATH_PARSER_NODE_CONST:
    *val = node->dat.val;
    return true;
  case ZM_MATH_PARSER_NODE_VAR:
    if( !node->dat.var->is_defined ){
      ZRUNERROR( ZM_ERR_MATH_PARSER_UNDEF_VAR, node->name );
      return false;
    }
    *val = node->dat.var->val;
    return true;
  case ZM_MATH_PARSER_NODE_FUNC:
    for( i=0; i<node->argc; i++ )
      if( !_zMathParserNodeEval( node->arg[i], &node->argv[i] ) ) return false;
    *val = node->dat.func->f( node->argv );
    return true;
  case ZM_MATH_PARSER_NODE_OP:
    if( node->op->id == ZM_MATH_PARSER_OP_SEQ || node->op->id == ZM_MATH_PARSER_OP_COMMA ){
      for( i=0; i<node->argc; i++ )
        if( !_zMathParserNodeEval( node->arg[i], val ) ) return false;
      return true;
    }
    if( node->op->id == ZM_MATH_PARSER_OP_LET ){
      if( !_zMathParserNodeEval( node->arg[1], val ) ) return false;
      node->arg[0]->dat.var->val = *val;
      node->arg[0]->dat.var->is_defined = true;
      return true;
    }
    if( !_zMathParserNodeEval( node->arg[0], &a1 ) ) return false;
    if( node->argc == 1 ){
      switch( node->op->id ){
      case ZM_MATH_PARSER_OP_POS: *val = a1;  return true;
      case ZM_MATH_PARSER_OP_NEG: *val = -a1; return true;
      case ZM_MATH_PARSER_OP_FCT: return _zMathParserFactorial( a1, val );
      default: ;
      }
      break;
    }
    if( !_zMathParserNodeEval( node->arg[1], &a2 ) ) return false;
    switch( node->op->id ){
    case ZM_MATH_PARSER_OP_ADD:   *val = a1 + a2;         return true;
    case ZM_MATH_PARSER_OP_SUB:   *val = a1 - a2;         return true;
    case ZM_MATH_PARSER_OP_MUL:   *val = a1 * a2;         return true;
    case ZM_MATH_PARSER_OP_DIV:   *val = a1 / a2;         return true;
    case ZM_MATH_PARSER_OP_MOD:   *val = fmod( a1, a2 );  return true;
    case ZM_MATH_PARSER_OP_POW:   *val = pow( a1, a2 );   return true;
    default: ;
    }
    break;
  default: ;
  }
  ZRUNERROR( ZM_ERR_FATAL );
  return false;
}

/* ********************************************************** */
/* printing
 * ********************************************************** */

static void _zMathParserNodeLabelFPrint(FILE *fp, const zMathParserNode *node)
{
  switch( node->type ){
  case ZM_MATH_PARSER_NODE_NUM:   fprintf( fp, "%.15g", node->dat.val ); break;
  case ZM_MATH_PARSER_NODE_CONST: fprintf( fp, "%s = %.15g", node->name, node->dat.val ); break;
  case ZM_MATH_PARSER_NODE_VAR:
    if( node->dat.var->is_defined )
      fprintf( fp, "%s = %.15g", node->name, node->dat.var->val );
    else
      fprintf( fp, "%s (undefined)", node->name );
    break;
  case ZM_MATH_PARSER_NODE_FUNC:  fprintf( fp, "%s()", node->name ); break;
  case ZM_MATH_PARSER_NODE_OP:    fprintf( fp, "%s", node->op->label ); break;
  default: ;
  }
  fprintf( fp, "\n" );
}

/* print children with a prefix, which is extended for grandchildren in prefix[len]. */
static void _zMathParserNodeChildFPrint(FILE *fp, const zMathParserNode *node, char *prefix, size_t len)
{
  int i;
  bool is_last;

  for( i=0; i<node->argc; i++ ){
    is_last = ( i == node->argc - 1 );
    prefix[len] = '\0';
    fprintf( fp, "%s%s", prefix, is_last ? "`-- " : "|-- " );
    _zMathParserNodeLabelFPrint( fp, node->arg[i] );
    strcpy( prefix + len, is_last ? "    " : "|   " );
    _zMathParserNodeChildFPrint( fp, node->arg[i], prefix, len + 4 );
  }
}

/* ********************************************************** */
/* parser
 * ********************************************************** */

/* initialize a parser of mathematical expressions. */
void zMathParserInit(zMathParser *parser)
{
  parser->tree = NULL;
  zListInit( &parser->varlist );
  zListInit( &parser->funclist );
}

/* destroy a parser of mathematical expressions. */
void zMathParserDestroy(zMathParser *parser)
{
  _zMathParserNodeFree( parser->tree );
  parser->tree = NULL;
  _zMathParserVarListDestroy( &parser->varlist );
  _zMathParserFuncListDestroy( &parser->funclist );
}

/* parse a mathematical expression. */
bool zMathParserParse(zMathParser *parser, const char *str)
{
  _zMathParserLexer lexer;

  _zMathParserNodeFree( parser->tree );
  parser->tree = NULL;
  lexer.str = lexer.cur = str;
  lexer.depth = 0;
  lexer.error = false;
  _zMathParserLexerNext( &lexer );
  if( !( parser->tree = _zMathParserExpr( &lexer, 0 ) ) ) return false;
  if( lexer.type != ZM_MATH_PARSER_TOKEN_END ){
    if( lexer.type == ZM_MATH_PARSER_TOKEN_CLOSE )
      _zMathParserLexerError( &lexer, "unmatched bracket" );
    else
      _zMathParserLexerUnexpected( &lexer );
    goto FAILURE;
  }
  if( !_zMathParserLink( parser, parser->tree ) ) goto FAILURE;
  return true;

 FAILURE:
  _zMathParserNodeFree( parser->tree );
  parser->tree = NULL;
  return false;
}

/* evaluate a mathematical expression. */
bool zMathParserEval(zMathParser *parser, double *val)
{
  if( !parser->tree ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_NO_EXPR );
    return false;
  }
  return _zMathParserNodeEval( parser->tree, val );
}

/* set a value of a variable. */
bool zMathParserSetVar(zMathParser *parser, const char *name, double val)
{
  zMathParserVar *var;

  if( !_zMathParserNameIsValid( name ) ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_INVALID_NAME, name ? name : "(null)" );
    return false;
  }
  if( _zMathParserConstFind( name ) ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_CONST, name );
    return false;
  }
  if( !( var = _zMathParserVarReg( &parser->varlist, name ) ) ) return false;
  var->val = val;
  var->is_defined = true;
  return true;
}

/* get a value of a variable. */
bool zMathParserGetVar(const zMathParser *parser, const char *name, double *val)
{
  const double *cval;
  zMathParserVar *var;

  if( !name ) return false;
  if( ( cval = _zMathParserConstFind( name ) ) ){
    *val = *cval;
    return true;
  }
  if( !( var = _zMathParserVarFind( &parser->varlist, name ) ) || !var->is_defined ) return false;
  *val = var->val;
  return true;
}

/* add a user function. */
bool zMathParserAddFunc(zMathParser *parser, const char *name, int argc, double (* f)(double*))
{
  zMathParserFuncListCell *cp;
  zMathParserFunc *func;

  if( !_zMathParserNameIsValid( name ) || argc < 0 || !f ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_INVALID_FUNC, name ? name : "(null)" );
    return false;
  }
  if( _zMathParserBuiltinFuncFind( name ) ){
    ZRUNERROR( ZM_ERR_MATH_PARSER_BUILTIN_FUNC, name );
    return false;
  }
  if( ( func = _zMathParserUserFuncFind( &parser->funclist, name ) ) ){
    if( func->argc != argc ){
      ZRUNERROR( ZM_ERR_MATH_PARSER_ARGC, name, func->argc, argc );
      return false;
    }
    func->f = f;
    return true;
  }
  if( !( cp = zAlloc( zMathParserFuncListCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  if( !zNameSet( &cp->data, name ) ){
    ZALLOCERROR();
    zFree( cp );
    return false;
  }
  cp->data.argc = argc;
  cp->data.f = f;
  zListInsertHead( &parser->funclist, cp );
  return true;
}

/* print the syntax tree of a mathematical expression. */
void zMathParserTreeFPrint(FILE *fp, const zMathParser *parser)
{
  char *prefix;

  if( !parser->tree ) return;
  _zMathParserNodeLabelFPrint( fp, parser->tree );
  if( !( prefix = zAlloc( char, parser->tree->depth * 4 + 1 ) ) ){
    ZALLOCERROR();
    return;
  }
  _zMathParserNodeChildFPrint( fp, parser->tree, prefix, 0 );
  zFree( prefix );
}
