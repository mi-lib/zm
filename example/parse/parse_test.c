#include <zm/zm_parse.h>

#define STR "x=0.5; a*sin(x*pi)^2 + b*{3*(1+2)+4}/[2, 4]"

int main(int argc, char *argv[])
{
  zMathParser parser;
  double val;

  zMathParserInit( &parser );
  zMathParserSetVar( &parser, "a", 2 );
  zMathParserSetVar( &parser, "b", 0.5 );
  printf( "expr: %s\n", argc > 1 ? argv[1] : STR );
  if( zMathParserParse( &parser, argc > 1 ? argv[1] : STR ) ){
    if( zMathParserEval( &parser, &val ) )
      printf( "eval = %g\n", val );
    zMathParserTreeFPrint( stdout, &parser );
  }
  zMathParserDestroy( &parser );
  return 0;
}
