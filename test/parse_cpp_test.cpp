#include <zm/zm_parse.h>

static double sum2(double *a){ return a[0] + a[1]; }

void assert_parser()
{
  zMathParser parser, empty;
  double val = 0, x;
  bool result;

  result = parser.setVar( "x", 3 ) && parser.addFunc( "sum2", 2, sum2 ) &&
    parser.parse( "y = sum2(x, 2)^2" ) && parser.eval( &val ) && val == 25 &&
    parser.getVar( "y", &x ) && x == 25;
  zEchoOff();
  result = result && !parser.parse( "sum2(1)" ) && !parser.eval( &val ) && !empty.eval( &val );
  zEchoOn();
  zAssert( C++::zMathParser, result && empty.tree == NULL );
}

int main()
{
  assert_parser();
  return 0;
}
