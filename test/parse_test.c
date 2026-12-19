#include <zm/zm_parse.h>

typedef struct{
  const char *expr;
  double val;
} expr_t;

/* check if expressions are parsed and evaluated to expected values. */
bool check_expr(zMathParser *parser, const expr_t expr[], int n)
{
  double val;
  int i;
  bool result = true;

  for( i=0; i<n; i++ ){
    if( !zMathParserParse( parser, expr[i].expr ) || !zMathParserEval( parser, &val ) ){
      eprintf( "failed to evaluate %s\n", expr[i].expr );
      result = false;
    } else
    if( !zIsTiny( val - expr[i].val ) ){
      eprintf( "%s = %.15g (expected %.15g)\n", expr[i].expr, val, expr[i].val );
      result = false;
    }
  }
  return result;
}

void assert_parse_arithmetic(void)
{
  zMathParser parser;
  const expr_t expr[] = {
    { "1+2", 3 },
    { "2*3+1*4/3", 2*3+1*4.0/3 },
    { "1-2-3", -4 },           /* left-associative */
    { "8/4/2", 1 },
    { "2^3^2", 512 },          /* right-associative */
    { "-2^2", -4 },            /* unary minus binds more loosely than ^ */
    { "2^-1", 0.5 },
    { "2*-3", -6 },
    { "1--1", 2 },
    { "1-+1", 0 },
    { "--1", 1 },
    { "3!", 6 },
    { "3!+1", 7 },
    { "2*3!", 12 },
    { "2^3!", 64 },
    { "-3!", -6 },
    { "(3+3)!", 720 },
    { "7%3", 1 },
    { "-7%3", -1 },            /* sign of the dividend as in C */
    { "7.5%2", 1.5 },
    { "1:4", 0.25 },
    { "(1+2)*(3+4)", 21 },
    { "{3*(1+2)+4}", 13 },
    { "[1+2]*3", 9 },
    { "1e3+1", 1001 },
    { "1.5e-3*1000", 1.5 },
    { ".5+1", 1.5 },
    { "  1 +\t2\n", 3 },
  };

  zMathParserInit( &parser );
  zAssert( zMathParserParse + zMathParserEval (arithmetic), check_expr( &parser, expr, sizeof(expr)/sizeof(expr_t) ) );
  zMathParserDestroy( &parser );
}

void assert_parse_func(void)
{
  zMathParser parser;
  const expr_t expr[] = {
    { "sin(0.5*pi)", 1 },
    { "1+abs(-2)", 3 },
    { "abs(-2)+1", 3 },
    { "sqrt(16)+abs(-2)", 6 },
    { "1*(-2)", -2 },
    { "1+(-2)", -1 },
    { "ln(e)", 1 },
    { "log(1000)", 3 },
    { "deg(pi)", 180 },
    { "rad(90)", zPI_2 },
    { "sin(pi/6)*2", 1 },
    { "cos(0)+tan(0)+asin(0)+acos(1)+atan(0)", 1 },
    { "cot(pi/4)+acot(1)", 1+zPI/4 },
    { "sinh(0)+cosh(0)+tanh(0)", 1 },
    { "coth(1)", 1/tanh(1.0) },
    { "exp(1)-e", 0 },
    { "sin((pi/2,0))", 0 },    /* comma operator in an argument */
  };

  zMathParserInit( &parser );
  zAssert( zMathParserParse + zMathParserEval (built-in functions), check_expr( &parser, expr, sizeof(expr)/sizeof(expr_t) ) );
  zMathParserDestroy( &parser );
}

void assert_parse_var(void)
{
  zMathParser parser;
  const expr_t expr[] = {
    { "a=3;a*2", 6 },
    { "a=1,2", 2 },            /* = binds more tightly than , */
    { "a", 1 },
    { "b=c=4;b+c", 8 },        /* right-associative */
    { "(a=2)*a", 4 },          /* operands are evaluated from left to right */
    { "a=1;b=2;(c=3;d=4);a+b+c+d", 10 },
    { "(a)=4;a", 4 },          /* a bracketed variable can be assigned as in C */
  };
  double val, x;
  bool result = true;

  zMathParserInit( &parser );
  zAssert( zMathParserParse + zMathParserEval (assignments), check_expr( &parser, expr, sizeof(expr)/sizeof(expr_t) ) );

  /* repeated evaluation with variables set outside */
  if( !zMathParserParse( &parser, "x^2 - 2*x + 1" ) ) result = false;
  for( x=-2; x<=2; x+=0.5 ){
    if( !zMathParserSetVar( &parser, "x", x ) || !zMathParserEval( &parser, &val ) || !zIsTiny( val - (x-1)*(x-1) ) ){
      eprintf( "x = %g: %g\n", x, val );
      result = false;
    }
  }
  if( !zMathParserGetVar( &parser, "x", &val ) || val != x - 0.5 ) result = false;
  if( !zMathParserGetVar( &parser, "pi", &val ) || val != zPI ) result = false;
  /* variables are kept over parsing */
  if( !zMathParserParse( &parser, "y = x + d" ) || !zMathParserEval( &parser, &val ) || val != x - 0.5 + 4 ) result = false;
  if( !zMathParserGetVar( &parser, "y", &val ) || val != x - 0.5 + 4 ) result = false;
  zAssert( zMathParserSetVar + zMathParserGetVar, result );

  result = true;
  zEchoOff();
  if( !zMathParserParse( &parser, "z+1" ) || zMathParserEval( &parser, &val ) ) result = false; /* undefined variable */
  if( zMathParserGetVar( &parser, "z", &val ) ) result = false;
  if( zMathParserGetVar( &parser, "w", &val ) ) result = false;
  if( zMathParserSetVar( &parser, "pi", 3 ) ) result = false;
  if( zMathParserSetVar( &parser, "1x", 3 ) ) result = false;
  if( zMathParserSetVar( &parser, "x y", 3 ) ) result = false;
  if( zMathParserSetVar( &parser, "", 3 ) ) result = false;
  if( zMathParserParse( &parser, "pi=4" ) ) result = false;
  if( zMathParserParse( &parser, "e=c=4" ) ) result = false;
  if( zMathParserParse( &parser, "3=4" ) ) result = false;
  if( zMathParserParse( &parser, "a+b=4" ) ) result = false;
  zEchoOn();
  zAssert( zMathParserSetVar + zMathParserParse (invalid variables), result );
  zMathParserDestroy( &parser );
}

static double user_sum3(double *a){ return a[0] + a[1] + a[2]; }
static double user_two(double *a){ return a ? 2 : 2; }
static double user_three(double *a){ return a ? 3 : 3; }

void assert_parse_user_func(void)
{
  zMathParser parser;
  double val;
  bool result = true;

  zMathParserInit( &parser );
  if( !zMathParserAddFunc( &parser, "sum3", 3, user_sum3 ) ||
      !zMathParserAddFunc( &parser, "two", 0, user_two ) ) result = false;
  if( !zMathParserParse( &parser, "sum3(1, 2*3, two()) + two()" ) ||
      !zMathParserEval( &parser, &val ) || val != 11 ) result = false;
  /* replaced functions apply to the parsed expression */
  if( !zMathParserAddFunc( &parser, "two", 0, user_three ) ||
      !zMathParserEval( &parser, &val ) || val != 13 ) result = false;
  if( !zMathParserParse( &parser, "sum3((1,2),3,4)" ) || !zMathParserEval( &parser, &val ) || val != 9 ) result = false;
  zEchoOff();
  if( zMathParserAddFunc( &parser, "sin", 1, user_two ) ) result = false;       /* built-in function */
  if( zMathParserAddFunc( &parser, "two", 1, user_two ) ) result = false;       /* different number of arguments */
  if( zMathParserAddFunc( &parser, "f", -1, user_two ) ) result = false;
  if( zMathParserAddFunc( &parser, "f", 0, NULL ) ) result = false;
  if( zMathParserAddFunc( &parser, "2f", 0, user_two ) ) result = false;
  if( zMathParserParse( &parser, "foo(1)" ) ) result = false;                   /* unknown function */
  if( zMathParserParse( &parser, "sum3(1,2)" ) ) result = false;                /* wrong number of arguments */
  if( zMathParserParse( &parser, "sum3((1,2,3))" ) ) result = false;
  if( zMathParserParse( &parser, "sin(1,2)" ) ) result = false;
  if( zMathParserParse( &parser, "sin()" ) ) result = false;
  if( zMathParserParse( &parser, "two(1)" ) ) result = false;
  zEchoOn();
  zAssert( zMathParserAddFunc, result );
  zMathParserDestroy( &parser );
}

void assert_parse_error(void)
{
  zMathParser parser;
  const char *expr[] = {
    "", "   ", "1 2 3", "1+", "*1", "!1", "(1+2", "1+2)", "(1+2]", "{1+2)", "((1)", "()",
    "sin(1", "sin(1]", "sin 1", "1e", "1.2.3", "2 $ 3", "a b", "1,", ";1", "x=", "=1",
  };
  double val;
  int i;
  bool result = true;

  zMathParserInit( &parser );
  zEchoOff();
  for( i=0; i<(int)(sizeof(expr)/sizeof(char*)); i++ ){
    if( zMathParserParse( &parser, expr[i] ) || parser.tree ){
      eprintf( "%s was parsed\n", expr[i] );
      result = false;
    }
  }
  if( zMathParserEval( &parser, &val ) ) result = false; /* no expression */
  /* evaluation errors */
  if( !zMathParserParse( &parser, "(-1)!" ) || zMathParserEval( &parser, &val ) ) result = false;
  if( !zMathParserParse( &parser, "3.5!" ) || zMathParserEval( &parser, &val ) ) result = false;
  zEchoOn();
  /* IEEE 754 arithmetic */
  if( !zMathParserParse( &parser, "1/0" ) || !zMathParserEval( &parser, &val ) || val != HUGE_VAL ) result = false;
  if( !zMathParserParse( &parser, "5%0" ) || !zMathParserEval( &parser, &val ) || !zIsNan( val ) ) result = false;
  if( !zMathParserParse( &parser, "171!" ) || !zMathParserEval( &parser, &val ) || val != HUGE_VAL ) result = false;
  zAssert( zMathParserParse + zMathParserEval (errors), result );
  zMathParserDestroy( &parser );
}

/* make a string of n repetitions of a pattern between head and tail. */
char *repeat(const char *head, const char *pattern, int n, const char *tail)
{
  char *str;
  int i;

  if( !( str = zAlloc( char, strlen(head) + strlen(pattern)*n + strlen(tail) + 1 ) ) ) return NULL;
  strcpy( str, head );
  for( i=0; i<n; i++ ) strcat( str, pattern );
  return strcat( str, tail );
}

bool check_parse_repeat(zMathParser *parser, const char *head, const char *pattern, int n, const char *tail, bool expected, double val_expected)
{
  char *str;
  double val;
  bool result = true;

  if( !( str = repeat( head, pattern, n, tail ) ) ) return false;
  zEchoOff();
  if( zMathParserParse( parser, str ) != expected ){
    eprintf( "%s%s x %d%s: unexpected result of parsing\n", head, pattern, n, tail );
    result = false;
  }
  zEchoOn();
  if( expected && ( !zMathParserEval( parser, &val ) || val != val_expected ) ){
    eprintf( "%s%s x %d%s = %g (expected %g)\n", head, pattern, n, tail, val, val_expected );
    result = false;
  }
  free( str );
  return result;
}

void assert_parse_depth(void)
{
  zMathParser parser;
  const int n = ZM_MATH_PARSER_MAX_NEST, d = ZM_MATH_PARSER_MAX_TREE_DEPTH;
  char *open, *close;
  bool result = true;

  zMathParserInit( &parser );
  /* nesting of brackets (the outermost expression counts one) */
  open = repeat( "", "(", n-1, "1" );
  close = repeat( open, ")", n-1, "" );
  if( !zMathParserParse( &parser, close ) ) result = false;
  free( open ); free( close );
  open = repeat( "", "(", n, "1" );
  close = repeat( open, ")", n, "" );
  zEchoOff();
  if( zMathParserParse( &parser, close ) ) result = false;
  zEchoOn();
  free( open ); free( close );
  /* nesting of unary and right-associative operators */
  result = check_parse_repeat( &parser, "", "-", n-1, "1", true, zIsOdd(n-1) ? -1 : 1 ) && result;
  result = check_parse_repeat( &parser, "", "-", n, "1", false, 0 ) && result;
  result = check_parse_repeat( &parser, "", "1^", n/2, "1", true, 1 ) && result;
  result = check_parse_repeat( &parser, "", "1^", n, "1", false, 0 ) && result;
  zAssert( zMathParserParse (depth of nesting), result );

  result = true;
  /* a sum of d terms makes a tree as deep as d */
  result = check_parse_repeat( &parser, "0", "+1", d-1, "", true, d-1 ) && result;
  result = check_parse_repeat( &parser, "0", "+1", d, "", false, 0 ) && result;
  result = check_parse_repeat( &parser, "0", "+1", 100000, "", false, 0 ) && result;
  /* sequences of ; and , do not make the tree deeper */
  result = check_parse_repeat( &parser, "a=0", ";a=a+1", 100000, "", true, 100000 ) && result;
  result = check_parse_repeat( &parser, "0", ",1", 100000, ",2", true, 2 ) && result;
  zAssert( zMathParserParse (depth of syntax tree), result );
  zMathParserDestroy( &parser );
}

/* check if the syntax tree is printed as expected. */
bool check_tree(zMathParser *parser, const char *expr, const char *expected)
{
  FILE *fp;
  char buf[BUFSIZ];
  size_t len;
  bool result = true;

  if( !zMathParserParse( parser, expr ) || !( fp = tmpfile() ) ) return false;
  zMathParserTreeFPrint( fp, parser );
  rewind( fp );
  len = fread( buf, 1, BUFSIZ-1, fp );
  buf[len] = '\0';
  fclose( fp );
  if( strcmp( buf, expected ) != 0 ){
    eprintf( "tree of %s:\n%s", expr, buf );
    result = false;
  }
  return result;
}

void assert_parse_tree(void)
{
  zMathParser parser;
  bool result = true;

  zMathParserInit( &parser );
  zMathParserSetVar( &parser, "x", 2 );
  result = check_tree( &parser, "1+abs(-x)*3^2!",
    "+\n"
    "|-- 1\n"
    "`-- *\n"
    "    |-- abs()\n"
    "    |   `-- -(neg)\n"
    "    |       `-- x = 2\n"
    "    `-- ^\n"
    "        |-- 3\n"
    "        `-- !\n"
    "            `-- 2\n" ) && result;
  /* arguments and the comma operator are distinguished */
  result = check_tree( &parser, "sin((pi,y))",
    "sin()\n"
    "`-- ,\n"
    "    |-- pi = 3.14159265358979\n"
    "    `-- y (undefined)\n" ) && result;
  /* a bracketed sequence is not merged into the outer sequence */
  result = check_tree( &parser, "1;(2;3);4",
    ";\n"
    "|-- 1\n"
    "|-- ;\n"
    "|   |-- 2\n"
    "|   `-- 3\n"
    "`-- 4\n" ) && result;
  zAssert( zMathParserTreeFPrint, result );
  zMathParserDestroy( &parser );
}

int main(void)
{
  assert_parse_arithmetic();
  assert_parse_func();
  assert_parse_var();
  assert_parse_user_func();
  assert_parse_error();
  assert_parse_depth();
  assert_parse_tree();
  return 0;
}
