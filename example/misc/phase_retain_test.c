#include <zm/zm_rand.h>

int main(void)
{
  double angle_min, angle_max;
  double angle_input, angle_result, a0, a1, da;
  int i;
  const int div = 100;

  angle_max = zDeg2Rad(720);
  angle_min = zDeg2Rad(-90);
  da = angle_max - angle_min;
  a0 = angle_min - da * 2;
  a1 = angle_max + da * 2;
  for( i=-div; i<=div; i++ ){
    angle_input = zInterDiv( a0, a1, (double)i/div );
    angle_result = zPhaseRetain( angle_input, angle_min, angle_max );
    printf( "%g %g %g %g\n", zRad2Deg(angle_input), zRad2Deg(angle_result), zRad2Deg(angle_min), zRad2Deg(angle_max) );
  }
  return 0;
}
