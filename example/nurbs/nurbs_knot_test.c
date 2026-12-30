#include <zm/zm_nurbs.h>

#define ORDER      3
#define POINT_NUM 200
#define TOL     1.0e-10

#define SCRIPTFILE "nurbs_knot.gp"

/* create the original curve. */
bool create_curve(zNURBS *nurbs)
{
  const double cp[][2] = { { 0, 0 }, { 1, 3 }, { 4, 3 }, { 5, 0 } };
  const int cp_num = sizeof(cp) / sizeof(cp[0]);
  int i;

  if( !zNURBSAlloc( nurbs, 2, cp_num, ORDER ) ) return false;
  for( i=0; i<cp_num; i++ )
    zVecSetElemList( zNURBSCP(nurbs,i), cp[i][0], cp[i][1] );
  return true;
}

/* output sampled points on a curve to a file. */
bool output_curve(const char *filename, const zNURBS *nurbs)
{
  FILE *fp;
  zVec v;
  int i;

  if( !( fp = fopen( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return false;
  }
  v = zVecAlloc( zVecSizeNC(zNURBSCP(nurbs,0)) );
  for( i=0; i<POINT_NUM; i++ )
    zVecValueNLFPrint( fp, zNURBSVec( nurbs, zNURBSKnotS(nurbs) + ( zNURBSKnotE(nurbs) - zNURBSKnotS(nurbs) ) * i / ( POINT_NUM - 1 ), v ) );
  zVecFree( v );
  fclose( fp );
  return true;
}

/* output control points of a curve to a file. */
bool output_cp(const char *filename, const zNURBS *nurbs)
{
  FILE *fp;
  int i;

  if( !( fp = fopen( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return false;
  }
  for( i=0; i<zNURBSCPNum(nurbs); i++ )
    zVecValueNLFPrint( fp, zNURBSCP(nurbs,i) );
  fclose( fp );
  return true;
}

/* output gnuplot commands to draw a curve, where the points at the knots are embedded. */
void output_script(FILE *fp, const char *operation, const char *curvefile, const char *cpfile, const zNURBS *nurbs)
{
  zVec v;
  int i;

  fprintf( fp, "set title \"%s: %s (%d control points)\" noenhanced\n", curvefile, operation, zNURBSCPNum(nurbs) );
  fprintf( fp, "plot \"%s\" with linespoints lc rgb \"gray\" dt 2 pt 4 title \"control points\", \\\n", cpfile );
  fprintf( fp, " \"%s\" with lines lc rgb \"blue\" lw 2 title \"curve\", \\\n", curvefile );
  fprintf( fp, " \"-\" with points lc rgb \"dark-green\" pt 8 ps 1.5 title \"knots\"\n" );
  v = zVecAlloc( zVecSizeNC(zNURBSCP(nurbs,0)) );
  for( i=nurbs->param.order; i<=zNURBSCPNum(nurbs); i++ )
    zVecValueNLFPrint( fp, zNURBSVec( nurbs, zNURBSKnot(nurbs,i), v ) );
  fprintf( fp, "e\n" );
  zVecFree( v );
}

/* output the step-th curve to a file named by the number, and the control points to that with a prefix c. */
bool output(FILE *fp, const char *operation, int step, const zNURBS *nurbs)
{
  char curvefile[BUFSIZ], cpfile[BUFSIZ];

  sprintf( curvefile, "%d", step );
  sprintf( cpfile, "c%d", step );
  if( !output_curve( curvefile, nurbs ) || !output_cp( cpfile, nurbs ) ) return false;
  output_script( fp, operation, curvefile, cpfile, nurbs );
  printf( "%s, %s (%s): knots =", curvefile, cpfile, operation );
  zNURBSKnotFPrint( stdout, nurbs );
  return true;
}

/* insert knots one by one, and then delete them in the reverse order. */
bool insert_delete_knot(FILE *fp, zNURBS *nurbs)
{
  const double knot[] = { 0.5, 0.25, 0.75 };
  int index[] = { 0, 0, 0 };
  const int knot_num = sizeof(knot) / sizeof(double);
  int i, step = 0;

  if( !output( fp, "original", step++, nurbs ) ) return false;
  for( i=0; i<knot_num; i++ ){
    if( ( index[i] = zNURBSInsertKnot( nurbs, knot[i] ) ) < 0 ) return false;
    if( !output( fp, "insert", step++, nurbs ) ) return false;
  }
  for( i=knot_num-1; i>=0; i-- ){
    if( !zNURBSDeleteKnot( nurbs, index[i], TOL ) ) return false;
    if( !output( fp, "delete", step++, nurbs ) ) return false;
  }
  return true;
}

int main(int argc, char *argv[])
{
  FILE *fp;
  zNURBS nurbs;
  bool result;

  if( !( fp = fopen( SCRIPTFILE, "w" ) ) ){
    ZOPENERROR( SCRIPTFILE );
    return 1;
  }
  fprintf( fp, "set multiplot layout 2,4\nset key below\nset size ratio -1\nset xrange [-0.5:5.5]\nset yrange [-0.5:3.5]\n" );
  if( ( result = create_curve( &nurbs ) ) ){
    result = insert_delete_knot( fp, &nurbs );
    zNURBSDestroy( &nurbs );
  }
  fprintf( fp, "unset multiplot\n" );
  fclose( fp );
  if( result ) printf( "To see the result, run: gnuplot -persist %s\n", SCRIPTFILE );
  return result ? 0 : 1;
}
