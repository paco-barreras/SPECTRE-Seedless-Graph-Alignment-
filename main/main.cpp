#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <GenEigsSolver.h>
#include <SymEigsSolver.h>
#include <MatOp/SparseGenMatProd.h>
#include <iostream>
#include "rg.h"
#include <algorithm>
#include <cstdlib>
#include <string>
#include <sstream>
#include <fstream>
#include <ctime>
//#include <windows.h>

using namespace std;
using namespace Eigen;
using namespace Spectra;

// Evaluates a matching, returning the precision and recall.
double* evaluateMatch(Graph &lg, Graph &rg, set<Match, CompareMatches> M) {
    int correct = 0, wrong = 0, numDeg2 = 0;
    
    // For precision
    for (std::set<Match, CompareMatches>::iterator it = M.begin(); it != M.end(); it++) {
		if (it->lnode == it->rnode) {
			correct++;
		}
		else {
			wrong++;
		}
	}

    // For recall
	for (int i = 0; i < lg.getNNodes() && i < rg.getNNodes(); i++) {
		if (lg.getNNeighbors(i) >= 2 && rg.getNNeighbors(i) >= 2) {
			numDeg2++;
		}
	}
    
    // The mapping induced by the matching
    vector<int> M_map(lg.getNNodes());
    fill(M_map.begin(), M_map.end(), -1);
    vector<bool> M_r(rg.getNNodes());
    fill(M_r.begin(), M_r.end(), false);
    
    for(set<Match, CompareMatches>::iterator it = M.begin(); it != M.end(); it++) {
        M_map[it->lnode] = it->rnode;
        M_r[it->rnode] = true;
    }
    cout << "Mapping built" << endl;
    
    // For edge correctness
    double countEdges = 0, preservedEdges = 0, ec = 0;
    int* nbrs;
    for(int i = 0; i < lg.getNNodes(); i++) {
        if( M_map[i] != -1 ) {
            nbrs = lg.getNeighbors(i);
            for(int j = 0; j < lg.getNNeighbors(i); j++) {
                // Check to see if the edge (i, nbrs[j]) in lg exists in rg by looking through the neighbours of M[i] to see if M[nbrs[j]] is one of them.
                if( M_map[nbrs[j]] != -1 && rg.edgeExists(M_map[i], M_map[nbrs[j]]) ) {
                    countEdges++;
                }
            }
        }
    }
    // For Induced Conserved Structure
    for(int i = 0; i < rg.getNNodes(); i++) {
        if( M_r[i] ) {
            nbrs = rg.getNeighbors(i);
            for(int j = 0; j < rg.getNNeighbors(i); j++) {
                if( M_r[nbrs[j]] )
                    preservedEdges++;
            }
        }
    }
    ec = countEdges/(lg.getNEdges()*2);
    double ics = countEdges/preservedEdges;
    

	double prec = double(correct) / (correct + wrong);
	double rec = double(correct) / numDeg2;

	static double ret[4];
    //ret[0] = prec; ret[1] = rec; ret[2] = ec;
    ret[0] = prec; ret[1] = rec; ret[2] = ec; ret[3] = ics;
	return ret;
}

// Write a matching set to a file
void writeMatching(string fname, set<Match, CompareMatches> M) {
    ofstream outfile;
    outfile.open(fname);
    for (auto it = M.begin(); it != M.end(); it++) {
        outfile << it->lnode << ", " << it->rnode << endl;
    }
    outfile.close();
}

set<Match, CompareMatches> readMatching(string fname) {
    ifstream infile;
    set<Match,CompareMatches> M;
    int i, j;
    
    try {
        infile.open( fname.c_str() );
        
        while ( infile >> i >> j )
        {
            Match m = { i, j, 1 };
            M.insert(m);
        }
        infile.close();
    }
    catch(...)
    {
        cout << "Problem reading the match file: " << __FILE__ << " " << __LINE__ << endl;
        return M;
    }
    return M;
}

// Writes precision and recall values from arrays prec and rec to the specified file name
void writeEvaluate(string fname, Graph* lg, Graph* rg, string typeStr, double* prec, double* rec, double* ec, double* ics, double* runtime, int kmin, int kinc, int kmax, int wmin, int winc, int wmax) {
	ofstream outfile;
	outfile.open(fname);

    // Write information about the networks in the first line
    outfile << lg->getNNodes() << "," << lg->getNEdges() << "," << rg->getNNodes() << "," << rg->getNEdges() << "," << lg->compareGraph(*rg) << endl;
    
	vector< pair<double, int> > C1 = lg->getCentralities(typeStr);
	vector< pair<double, int> > C2 = rg->getCentralities(typeStr);
	list<Match> A0;
	int correct, wrong, ind;

	for (int k = kmin; k <= kmax; k += kinc) {
		for (int w = wmin; w <= wmax; w += winc) {
			A0 = lg->SelectSeeds(*rg, k, w, C1, C2);
			correct = 0; wrong = 0;
			for (list<Match>::iterator it = A0.begin(); it != A0.end(); it++) {
				if (it->lnode == it->rnode) {
					correct++;
				}
				else {
					wrong++;
				}
			}
            ind = int((k - kmin) / kinc)*wmax + (w - wmin) / winc;
			outfile << k << "," << w << "," << prec[ind] << "," << rec[ind] << "," << ec[ind] << "," << ics[ind] << "," << correct << "," << wrong << "," << runtime[ind] << endl;
		}
	}
	outfile.close();
}


int main(void) {
	//Read the graph
	//string graph_file = "FB_Stanford_Ego_Leskovec.txt";
	//string graph_file = "test.txt";
	string graph_file = "FB_Stanford_Gemsec_Artists.txt";
	//string graph_file = "ba_test.txt";
    //string graph_file = "LJ_Stanford.txt";

	//correlatedGraphs(graph_file, 0.8);

	Graph * lg = new Graph(false);
	lg->readGraph("lgraph.txt");

	Graph* rg = new Graph(false);
	rg->readGraph("rgraph.txt");
    
    // Parameters for the gridsearch across top seeds and window size
    int kmin = 20, kinc = 10, kmax = 100;
    int wmin = 1, winc = 1, wmax = 3;

	cout << "Graph imported, similarity " << lg->compareGraph(*rg) << endl;
	cout << lg->getNNodes() << " nodes, " << lg->getNEdges() << " edges." << endl;
	cout << rg->getNNodes() << " nodes, " << rg->getNEdges() << " edges." << endl;

	// For evaluating performance
	double* vals;
    time_t pastTime;
    int arrSize = int((kmax - kmin) / kinc + 1)*int((wmax - wmin) / winc + 1);
    int ind;
	double* prec = new double[arrSize];
	double* rec = new double[arrSize];
    double* ec = new double[arrSize];
    double* ics = new double[arrSize];
    double* runtime = new double[arrSize];
    string fname;
    
	// Run SPECTRE and store precision and recall
	for (int k = kmin; k <= kmax; k += kinc) {
		for (int w = wmin; w <= wmax; w += winc) {
            ind = int((k - kmin) / kinc)*wmax + (w - wmin) / winc;
            pastTime = time(0);
            set<Match, CompareMatches> M = lg->SPECTRE(*rg, k, w, "ev", 4, 0.75, 5);
            runtime[ind] = time(0) - pastTime;
            vals = evaluateMatch(*lg, *rg, M);

			prec[ind] = vals[0];
			rec[ind] = vals[1];
            ec[ind] = vals[2];
            ics[ind] = vals[3];
            cout << "(" << k << ", " << w << "): " << vals[0] << ", " << vals[1] << ", " << vals[2] << ", " << vals[3] << " in " << runtime[ind] << " secs" << endl;
            
            // Write this matching to a file
            fname = "matching_" + to_string(k) + "_" + to_string(w) + ".csv";
            writeMatching(fname, M);
		}
	}

    // Plot the values of the performance metrics
	for (int k = kmin; k <= kmax; k += kinc) {
		for (int w = wmin; w <= wmax; w += winc) {
            ind = int((k - kmin) / kinc)*wmax + (w - wmin) / winc;
			cout << "(" << k << ", " << w << "): " << vals[0] << ", " << vals[1] << " in " << runtime[ind] << " secs" << endl;
		}
	}

    // Write the results to a file
	writeEvaluate("eval.csv", lg, rg, "ev", prec, rec, ec, ics, runtime, kmin, kinc, kmax, wmin, winc, wmax);

	// Send an email with the results
	//char* cmd = "curl smtps://smtp.gmail.com:465 -v --mail-from mikhailh1234@gmail.com --mail-rcpt m.hayhoe@icloud.com --ssl -u mikhailh1234@gmail.com:1337pass -T eval.csv -k --anyauth";
	//WinExec(cmd, SW_HIDE);

	//list<Match> seed(A.begin(),A.end());
	//set<Match, CompareMatches> EWS = g->expandWhenStuck(*g, seed, 1, true, 6, 2*g->getNNodes());

	return 0;
}

int main2() {

	Barabasi_Albert * g = new Barabasi_Albert(10000);
	g->build(10);

	g->writeGraph("ba_test.txt");

	return 0;
}

int main3() {
    string graph_file = "FB_Stanford_Gemsec_Artists.txt";
    
    correlatedGraphs(graph_file, 0.8);
    
    Graph * lg = new Graph(false);
    lg->readGraph("lgraph.txt");
    
    Graph* rg = new Graph(false);
    rg->readGraph("rgraph.txt");
    
    return 0;
}
