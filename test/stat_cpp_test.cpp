#include <zm/zm_stat.h>

void assert_histogram()
{
  double data[] = { 0.5, 1.5, 1.7, 3.9, 4.0, 9.9, 10.0 };
  bool result, result_num = false, result_range = false, result_auto = false;

  zHistogram h{ data, 7, 0, 10, 5 };
  result = h.binSize() == 5 && h.binCount( 0 ) == 3 && h.binCount( 1 ) == 1 && h.binCount( 2 ) == 1 && h.binCount( 3 ) == 0 && h.binCount( 4 ) == 2;
  result = result && h.binMin( 0 ) == 0 && h.binMax( 0 ) == 2 && h.binMid( 1 ) == 3 && h.binMin( 4 ) == 8 && h.binMax( 4 ) == 10;
  zAssert( C++::zHistogram (create + bin), result );
  h.vote( 5 );
  result = h.binCount( 2 ) == 2;
  h.binClear();
  zAssert( C++::zHistogram (vote + clear), result && h.binCount( 0 ) == 0 && h.binCount( 4 ) == 0 );
  zHistogram g{ std::move( h ) };
  result = !h.bin && g.binSize() == 5 && g.createAuto( data, 7, 3 ) && g.binSize() == 3 && g.binCount( 0 ) + g.binCount( 1 ) + g.binCount( 2 ) == 7;
  result = result && g.allocBin( -1, 1, 4 ) && g.binSize() == 4 && g.binCount( 3 ) == 0;
  g.destroy();
  g.destroy();
  zAssert( C++::zHistogram (move + createAuto + allocBin + destroy), result && !g.bin && g.binSize() == 0 );
  g.min = 1; g.max = 2;
  zAssert( C++::zHistogram (init), g.init() == &g && g.min == 0 && g.max == 0 && !g.bin );
  try{ zHistogram e{ 0, 1, 0 }; } catch( std::invalid_argument & ){ result_num = true; }
  try{ zHistogram e{ 1, 1, 3 }; } catch( std::invalid_argument & ){ result_range = true; }
  try{ zHistogram e{ data, 7, 1 }; } catch( std::invalid_argument & ){ result_auto = true; }
  zAssert( C++::zHistogram (invalid), result_num && result_range && result_auto );
}

int main()
{
  assert_histogram();
  return 0;
}
