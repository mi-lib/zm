#include <zm/zm_nurbs.h>

#define ORDER     3
#define STEP    500

#define DATAFILE   "nurbs_fit.dat"
#define SCRIPTFILE "nurbs_fit.gp"

/* shapes, where s is in the range from 0 to 1 */

void shape_square(double s, zVec p)
{
  s *= 3;
  zVecSetElemList( p, s < 1 ? 0.0 : ( s < 2 ? s-1 : 1.0 ), s < 1 ? s : ( s < 2 ? 1.0 : 3-s ) );
}

void shape_peak(double s, zVec p)
{
  zVecSetElemList( p, s, 1.0 / ( 1 + zSqr(25*(s-0.4)) ) );
}

void shape_helix(double s, zVec p)
{
  zVecSetElemList( p, cos(4*zPI*s), sin(4*zPI*s), 1.5*s );
}

typedef struct{
  const char *name;
  void (* shape)(double,zVec);
  int dim;
  int point_num;
  int cp_num;
} shape_t;

const shape_t shape_list[] = {
  { "square", shape_square, 2, 61, 12 },
  { "peak",   shape_peak,   2, 60, 12 },
  { "helix",  shape_helix,  3, 30, 10 },
};
#define SHAPE_NUM ( (int)( sizeof(shape_list) / sizeof(shape_t) ) )

typedef struct{
  const char *name;
  int flag;
} fit_t;

const fit_t fit_list[] = {
  { "0",                  0 },
  { "PARAM",              ZM_NURBS_FIT_PARAM },
  { "KNOT",               ZM_NURBS_FIT_KNOT },
  { "PARAM|KNOT",         ZM_NURBS_FIT_PARAM | ZM_NURBS_FIT_KNOT },
  { "PARAM|KNOT|FIX_END", ZM_NURBS_FIT_PARAM | ZM_NURBS_FIT_KNOT | ZM_NURBS_FIT_FIX_END },
  { "ALL",                ZM_NURBS_FIT_ALL },
};
#define FIT_NUM ( (int)( sizeof(fit_list) / sizeof(fit_t) ) )

void create_points(const shape_t *shape, double noise, zVecArray *point)
{
  int i, j;

  zVecArrayAlloc( point, shape->dim, shape->point_num );
  for( i=0; i<shape->point_num; i++ ){
    shape->shape( (double)i / ( shape->point_num - 1 ), *zArrayElemNC(point,i) );
    for( j=0; j<shape->dim; j++ )
      zVecArrayElem(point,i,j) += zRandF(-noise,noise);
  }
}

/* output data blocks of a fitted curve: 1. points and vectors from them to the corresponding points on the
 * curve, 2. the curve, 3. the control points, and 4. the points at the interior knots. It returns the root mean square error. */
double output_data(FILE *fp, const zNURBS *nurbs, const zVecArray *point, const zVec t)
{
  zVec v;
  double e = 0;
  int i;

  v = zVecAlloc( zVecSizeNC(*zArrayElemNC(point,0)) );
  for( i=0; i<zArraySize(point); i++ ){
    zNURBSVec( nurbs, zVecElemNC(t,i), v );
    zVecSubDRC( v, *zArrayElemNC(point,i) );
    e += zVecSqrNorm( v );
    zVecValueFPrint( fp, *zArrayElemNC(point,i) );
    zVecValueNLFPrint( fp, v );
  }
  fprintf( fp, "\n\n" );
  for( i=0; i<=STEP; i++ )
    zVecValueNLFPrint( fp, zNURBSVec( nurbs, zNURBSKnotS(nurbs) + ( zNURBSKnotE(nurbs) - zNURBSKnotS(nurbs) ) * i / STEP, v ) );
  fprintf( fp, "\n\n" );
  for( i=0; i<zNURBSCPNum(nurbs); i++ )
    zVecValueNLFPrint( fp, zNURBSCP(nurbs,i) );
  fprintf( fp, "\n\n" );
  for( i=nurbs->param.order+1; i<zNURBSCPNum(nurbs); i++ )
    zVecValueNLFPrint( fp, zNURBSVec( nurbs, zNURBSKnot(nurbs,i), v ) );
  fprintf( fp, "\n\n" );
  zVecFree( v );
  return sqrt( e / zArraySize(point) );
}

/* output gnuplot commands to draw a fitted curve */
void output_script(FILE *fp, const shape_t *shape, int i, double error)
{
  fprintf( fp, "set title \"flag = %s (RMS error = %.3g)\" noenhanced\n", fit_list[i].name, error );
  fprintf( fp, "%s \"%s\" index %d with linespoints lc rgb \"gray\" dt 2 pt 4 title \"control points\", \\\n",
    shape->dim == 3 ? "splot" : "plot", DATAFILE, i*4+2 );
  fprintf( fp, " \"\" index %d with lines lc rgb \"blue\" lw 2 title \"curve\", \\\n", i*4+1 );
  fprintf( fp, " \"\" index %d with vectors nohead lc rgb \"red\" notitle, \\\n", i*4 );
  fprintf( fp, " \"\" index %d with points lc rgb \"red\" pt 7 ps 0.5 title \"points\", \\\n", i*4 );
  fprintf( fp, " \"\" index %d with points lc rgb \"dark-green\" pt 8 ps 1.5 title \"knots\"\n", i*4+3 );
}

/* fit NURBS curves to points by each combination of flags */
bool fit(const shape_t *shape, const zVecArray *point)
{
  FILE *fp_data, *fp_script;
  zNURBS nurbs;
  zVec t;
  double e;
  int i, count;

  if( !( fp_data = fopen( DATAFILE, "w" ) ) ){
    ZOPENERROR( DATAFILE );
    return false;
  }
  if( !( fp_script = fopen( SCRIPTFILE, "w" ) ) ){
    ZOPENERROR( SCRIPTFILE );
    fclose( fp_data );
    return false;
  }
  fprintf( fp_script, "set multiplot layout 2,3\nset key below\n" );
  if( shape->dim == 2 ) fprintf( fp_script, "set size ratio -1\n" );
  t = zVecAlloc( shape->point_num );
  for( i=0; i<FIT_NUM; i++ ){
    zNURBSAlloc( &nurbs, shape->dim, shape->cp_num, ORDER );
    zNURBSChordLengthParam( &nurbs, point, t );
    count = zNURBSFit( &nurbs, point, t, fit_list[i].flag, 0, 0 );
    e = output_data( fp_data, &nurbs, point, t );
    output_script( fp_script, shape, i, e );
    printf( "flag = %-18s: RMS error = %.10g, iteration = %d\n", fit_list[i].name, e, count );
    zNURBSDestroy( &nurbs );
  }
  fprintf( fp_script, "unset multiplot\n" );
  zVecFree( t );
  fclose( fp_data );
  fclose( fp_script );
  return true;
}

int main(int argc, char *argv[])
{
  zVecArray point;
  int i = 0;
  bool result;

  if( argc > 1 )
    for( ; i<SHAPE_NUM; i++ )
      if( strcmp( argv[1], shape_list[i].name ) == 0 ) break;
  if( i == SHAPE_NUM ){
    eprintf( "Usage: %s [square|peak|helix] [magnitude of noise]\n", argv[0] );
    return 1;
  }
  zRandInit();
  create_points( &shape_list[i], argc > 2 ? atof( argv[2] ) : 0.01, &point );
  if( ( result = fit( &shape_list[i], &point ) ) )
    printf( "To see the result, run: gnuplot -persist %s\n", SCRIPTFILE );
  zVecArrayFree( &point );
  return result ? 0 : 1;
}
