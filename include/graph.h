/**
    @file
    @author Rodrigo R. Paim
    @date 17/08/2013
    @section DESCRIPTION
    Header file of a simple graph implementation. For more information, look at Graph description.
*/

#ifndef GRAPH_H
#define GRAPH_H

#include "edge.h"
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <stdint.h>
#include <unordered_map>
/**
This class is responsible for storing a graph with #_nodes vertices having IDs between 0 and n − 1 and its _nEdges labels. It can be directed (even though it is not fully implemented in some parts) or not, labeled or not. Moreover, each one of the _nLabels labels is a string, although it is not necessarily the best strategy due to high memory consumption. Each string is only stored once in #_labels to amortize this problem, even though multiple nodes may have it as a label. If the graph is undirected, each edge is stored twice.


Edges are stored sequentially in a unique giant array #__edges__ to optimize memory requests and try to have more cache hits. On the other hand, all the edge manipulations are done with #_edges.
*/
class Graph
{
private:
    int *           __edges__; /**< Contiguous memory storage of the edges. Should not be referenced directly */
    
    // For adding marks to neighboring pairs in the matching algorithms
    void addMarks(int left_node, int right_node, Graph& g, std::set<Match, CompareMatches>& score, std::unordered_map<uint64_t, int>& score_map, std::vector<bool>& leftMatched, std::vector<bool>& rightMatched);
    // For adding the pair in it to the matching M
    void doMatch(std::set<Match, CompareMatches>::iterator it, std::set<Match, CompareMatches>& M, Graph& g, std::set<Match, CompareMatches>& score, std::vector<bool>& leftMatched, std::vector<bool>& rightMatched);
    // For clearing out already-matched pairs from score and score_map
    void cleanScores(std::set<Match, CompareMatches>& score, std::vector<bool>& leftMatched, std::vector<bool>& rightMatched);
    
    
protected:
    int             _nodes; /**< Number of nodes in the graph */
    int *           _nEdges; /**< Degree of each vertex */
    std::map<int , int> _nodeIDtoint;
    std::map<int , int> _inttonodeID;
    int **          _edges; /**< Array of pointers to the edges of each node. Each pointer points to the first position the edges of a vertex is stored in #__edges__. Use always this instead of #_edges. For example, if you want to pick the first edge of node 2, you have to call #_edges[ 1 ][ 0 ] */
    bool            _directed; /**<Boolean variable to store whether the graph is directed (true) or not.*/

    /**
        Reserves memory for a graph with @a n nodes. It basically allocates memory for #_nEdges and #_edges
        @param n Value for the number of vertices
    */
    void    initialize( int n );
    std::string createMatchID( int i, int j );
    void untokenizeMatchID( std::string str, int & first, int & second );
    
    uint64_t matchID( int l, int r );
    void undoMatchID( uint64_t ID, int& l, int& r );

public:
    /**
        Default constructor. Sets all int parameters to 0 and points all the arrays to NULL
        @param directed Value for #_directed
        @param labeled Value for #_labeled
    */
    Graph( bool directed = true);
    Graph( const Graph & g , double s );
    Graph( const Graph & g , double s , double t);


    Graph( const Graph & g );




    /**
        Destructor: Cleans #_labels and #_nodeLabel if #_nLabels is away from 0; cleans #__edges__, #_edges and #_nEdges if _nodes is away from 0. If these previous variables are 0, then it does not do anything to avoid Segmentation Fault
    */
    virtual ~Graph(); //Destructor


    /**
        Getter for #_nodes
        @return #_nodes
    */
    int             getNNodes();
    std::map<int , int> getnodeIDtoint();
    std::map<int , int> getinttonodeID();

    /**
        Calculates the number of edges in the graph
        @return @f$ \sum_{i=0}^{\_nodes-1} \_nEdges[ i ] @f$ if #_directed, @f$ \frac{1}{2}\sum_{i=0}^{\_nodes-1} \_nEdges[ i ] @f$ otherwise
    */
    int             getNEdges();

    /**
        Getter for #_labeled
        @return #_labeled
    */

    /**
        Getter for #_directed
        @return #_directed
    */
    bool            isDirected();

    /**
        Getter for the number of neighbors of a vertex
        @param index Target vertex
        @return #_nEdges[ index ]
    */
    int             getNNeighbors( int index );

    /**
        Getter for the array of neighbors of a vertex
        @param index Target vertex
        @return #_edges[ index ]
    */
    int *           getNeighbors( int index );

    /**
        Getter for the label of a vertex
        @param index Target vertex
        @return #_nodeLabel[ index ]
    */

    /**
        Method to check if an edge connecting @a u and @a v exists or not. As the edge set of a vertex is sorted, a binary search is performed, reducing the complexity to @f$log \; \delta @f$, where @f$\delta @f$ is the degree of @a u
        @param u Source vertex
        @param v Destination vertex
        @return #_edges[ u ][ binary_search( u, v ) ] == v
    */
    bool            edgeExists( int u, int v );

    /**
        Creates the graph from a list of Edge. This list must not contain Edge repetitions, because no check is performed. Iterates over all the entries once to discover the degree of each node and them store everything in the second iteration.
        @param nodes Number of nodes
        @param le List of Edge with the edges to be included in the graph
    */
    void            createGraph( int nodes, std::list< Edge > & le );

    /**
        Reads the graph edges from a text file. This file must be in a specific format: the first line has one int corresponding to #_nodes and all the other lines have two values, corresponding to the endpoints of the edges. These values must be in the range @f$[0,\_nodes-1]@f$ and edges cannot be repeated. If the graph is not directed, each edge will be stored twice, so the order is not important in this case (take care about this).
        @param filename Text file in the forementioned format with the graph structure
        @deprecated I/O cost makes this approach unfeasible for big graphs
    */
    void            readGraph( std::string filename );

    void            writeGraph( std::string output_file );
    
    /**
        Iterates through the edges to form triplets that are then used to initialize a CRS matrix using the 
        Eigen sparse library.
    */
    Eigen::SparseMatrix<double>           getCCSAdjacency();
    
    /**
        Obtain eigenvector centralities of each node and returns it as a pair of <centrality,index>
    */
    std::vector<std::pair<double,int>> getCentralities(std::string str);

    /**
    Obtain indices of the giant component of the graph
    */
    std::vector<int> getGiantComponent();
    /**
        Select the seeds to use as noisy seeds in the algorithm from the top k centrality nodes of myself
        and *rg, with a window size of w.
     */
    std::list<Match>     SelectSeeds(Graph & g, int k, int w, std::vector< std::pair<double, int> > C1, std::vector< std::pair<double, int> > C2);
    
    /**
        Take a noisy seed set A0 and expand on it to make a perfect matching A.
    */
    std::set<Match, CompareMatches> BuildAndExpand(int r, Graph & g, std::list<Match> A0);
    
    /**
        Take a perfect matching A and percolate it through the graph.
    */
    std::set<Match, CompareMatches> Percolate(Graph & g, std::set<Match, CompareMatches> A, std::vector< std::pair<double, int> >& C1, std::vector< std::pair<double, int> >& C2);
    
    /**
        Perform the SPECTRE algorithm.
    */
    std::set<Match, CompareMatches> SPECTRE(Graph & g, int k, int w, std::string typeStr, int r, float frac, int maxIt);
    
    /**
        Compares the edge set @f$ E @f$ of the object with the edge set @f$ E' @f$ of another graph and returns the Sørensen–Dice coefficient of them two. The graph to be compared with must have the same vertex set of the current object and each vertex must have the same unique ID in them both.
        @param g Graph whose edge set will be compared with the current object
        @return @f$ 2\frac{\vert E \cap E' \vert}{\vert E \vert + \vert E' \vert} @f$
    */
	double          compareGraph( const Graph & g );
	std::set<Match, CompareMatches> pgm(Graph & g, std::list< Match> & seed,int r, bool flag);
	std::set<Match, CompareMatches> expandWhenStuck(Graph & g, std::list< Match> & seed,int r, bool flag, int push_level, int push_size);
	std::string retrieveString( char* buf );
	void display_time(const char *str);
	void clearing(const Graph & g, std::set<Match, CompareMatches> matches,int r, std::string filename);
};

bool bern(double s);

void sampleEdgeList ( std::string inputfilename, std::string outputfilename, double s);
/*
Find the first element with -1 or return -1 if there isn't any
*/
int getUnassignedNode(std::vector<int> vec);

int getMode(std::vector<int> vec);

double l2_norm(std::vector<double> const& u);

void inducedSubgraph(std::string inputfilename, std::vector<int> nodes);

/*
Reads graph file and creates two samples by sampling edges with probability s, then intersects the giant components
until we get two correlated graphs on the same nodes that are connected. 
*/
void correlatedGraphs( std::string inputfilename, double s);


#endif


