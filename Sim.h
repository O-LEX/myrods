#pragma once
#include "structs.h"
#include <functional>
#include <vector>

#define COSSERAT_THREAD_BATCH (90)
#define COSSERAT_THREAD_BATCH_STATIC (128)

using namespace std;

class Sim {
public:
	/// Data

	vector<Seg> segs;
	vector<Vert> verts;
	vector<RestAngle> restAngles;

	vector<Eigen::Vector3d> lastVels;
	vector<Eigen::Vector3d> vels;

	// Index tables

	vector<int> vertSegIndices;		// Prefix sum of the number of segments connected to each vertex
	vector<int> vertSegIds;			// Segment ids connected to each vertex

	vector<int> segAngleIndices;	// Prefix sum of the number of rest angles connected to each segment
	vector<int> segAngleIds;		// Rest angle ids connected to each segment

	/// Simulation settings

	float maxH = 1 / 120.f;			// Maximum time step size allowed

	MetaData meta;
	int stepCounter = 0;			// A counter of how many substeps have been taken

	bool multithreaded = false;

	/// Render settings

	float meshPhongThreshold = 0.5f;// Phong sin angle for mesh export
	float meshHeightLen = 0.025f;	// Mesh export seg sample length
	int meshRadialSegs = 12;		// Mesh export seg radial segments
	float meshJunctionPenalty = 0;	// Phong penalty for junctions (vertices with more than 2 segments)
	int meshExcludeInlinePhong = 0;	// Exclude inline vertices from phong breaking

	float renderDensity = 1.f;		// Fake density used for estimating rod volume
	float renderRadius = 0.01f;		// Radius of the rods
	float renderByDensity = 0.f;	// A blend of whether to render the rods scaled by vertex mass

	// Set this to a function that returns the external force on a vertex
	// Arguments are the simulation, the vertex and the simulation time
	std::function<Eigen::Vector3d(Sim*, Vert&, float)> externalForce = nullptr;

private:

	vector<Eigen::Vector3d> dxs;				// Displacements for VBD
	vector<int> vertexLastSegment;	// Last segment connected to a vertex. Only used for initialization

	void startIterate();
	void iterate();
	void endIterate();

	void iterateVertVBD();
	void iterateSegLambda();

public:
	Sim();
	~Sim();

	// CALL THIS after adding all vertices, segments and rest angles.
	// Initializes the simulation and generates all the index tables
	void init();

	// Add a vertex to the simulation
	void addVertex(Eigen::Vector3d pos);
	// Add a segment linking two vertices
	void addSegment(Eigen::Vector2i i, float kss = 1e2f, float density = 1.f);
	// Add a rest angle between two segments for bending/twisting
	void addRestAngle(Eigen::Vector2i i, float kbt = 1.f);

	// Pin a vertex in place
	void pinVertex(int i);
	// Pin segment in place
	void pinSegment(int i);

	// Uses a single time step to advance the simulation
	void step(float dt);
	// Advances the simulation until the given time using multiple time steps
	float advance(float dt);
};

// Example generation functions
Sim* generateCantileverExample();
Sim* generateVBDFailureExample();
