#include <zm/zm_graph.h>

typedef struct{ int id; } node_data_t;
typedef struct{ double cost; } edge_data_t;
ZEDA_DEF_GRAPH_CLASS( node_t, edge_t, node_data_t, edge_data_t );

node_t *add_node(zGraph *graph, int id)
{
  node_t *node;

  if( ( node = zGraphAddNode( graph, node_t ) ) ) node->data.id = id;
  return node;
}

edge_t *connect(zGraph *graph, node_t *n1, node_t *n2, double cost)
{
  edge_t *edge;

  if( ( edge = zGraphConnect( graph, edge_t, n1, n2 ) ) ) edge->data.cost = cost;
  return edge;
}

void graph_print(zGraph *graph)
{
  node_t *node;
  zGraphHalf *half;

  printf( "%s graph: %d nodes, %d edges\n", graph->directed ? "directed" : "undirected", zGraphNodeNum(graph), zGraphEdgeNum(graph) );
  zGraphForEachNode( graph, node_t, node ){
    printf( " [%d] out=%d in=%d :", node->data.id, zGraphNodeOutNum(node), zGraphNodeInNum(node) );
    zGraphNodeForEachOut( node, half )
      printf( " ->[%d](%g)", zGraphOutNeighbor(half,node_t)->data.id, zGraphOutEdge(half,edge_t)->data.cost );
    zGraphNodeForEachIn( node, half )
      printf( " <-[%d](%g)", zGraphInNeighbor(half,node_t)->data.id, zGraphInEdge(half,edge_t)->data.cost );
    printf( "\n" );
  }
}

int node_destroy_count = 0, edge_destroy_count = 0;
void node_destroy(zGraphNode *node){ node_destroy_count++; }
void edge_destroy(zGraphEdge *edge){ edge_destroy_count++; }

#define N 4

void test(bool directed)
{
  zGraph graph;
  node_t *node[N], *np;
  edge_t *ep;
  zGraphNode *nnext;
  zGraphEdge *enext;
  int i;

  zGraphInit( &graph, directed, node_destroy, edge_destroy );
  for( i=0; i<N; i++ ) node[i] = add_node( &graph, i+1 );
  connect( &graph, node[0], node[1], 10 );
  connect( &graph, node[0], node[2], 20 );
  connect( &graph, node[1], node[3], 10 );
  connect( &graph, node[2], node[3],  5 );
  connect( &graph, node[3], node[3],  1 ); /* self-loop */
  graph_print( &graph );
  printf( "find 1->3: %s, 3->1: %s\n",
    zGraphFindEdge( &graph, edge_t, node[0], node[2] ) ? "found" : "none",
    zGraphFindEdge( &graph, edge_t, node[2], node[0] ) ? "found" : "none" );
  printf( ">> delete the edge 1-2\n" );
  zGraphDeleteEdge( &graph, zGraphFindEdge( &graph, edge_t, node[0], node[1] ) );
  graph_print( &graph );
  printf( ">> delete the node 4\n" );
  zGraphDeleteNode( &graph, node[3] );
  graph_print( &graph );
  printf( ">> delete isolated nodes in the loop\n" );
  zGraphSafeForEachNode( &graph, node_t, np, nnext )
    if( zGraphNodeDegree( np ) == 0 ) zGraphDeleteNode( &graph, np );
  graph_print( &graph );
  printf( ">> delete all edges in the loop\n" );
  zGraphSafeForEachEdge( &graph, edge_t, ep, enext )
    zGraphDeleteEdge( &graph, ep );
  graph_print( &graph );
  printf( ">> destroy\n" );
  zGraphDestroy( &graph );
  graph_print( &graph );
  printf( "destroyed nodes=%d, edges=%d\n\n", node_destroy_count, edge_destroy_count );
  node_destroy_count = edge_destroy_count = 0;
}

int main(void)
{
  test( false );
  test( true );
  return 0;
}
