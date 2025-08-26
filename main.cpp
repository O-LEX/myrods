#include "Sim.h"
#include <iostream>

using namespace std;

// Forward declaration of the cantilever example function
Sim* generateCantileverExample();

Sim* sim = nullptr;

void initScene() {
	// Create the cantilever example simulation
	sim = generateCantileverExample();
	
	if (!sim) {
		cout << "Failed to create simulation!" << endl;
		exit(-1);
	}
	
	// Initialize the simulation
	sim->init();
	
	cout << "Cantilever simulation initialized successfully!" << endl;
	cout << "Number of vertices: " << sim->verts.size() << endl;
	cout << "Number of segments: " << sim->segs.size() << endl;
	cout << "Number of rest angles: " << sim->restAngles.size() << endl;
}

int main(int argc, char** argv) {
	cout << "Starting cantilever example..." << endl;
	
	initScene();
	
	// Run a few simulation steps as a test
	cout << "Running simulation steps..." << endl;
	for (int i = 0; i < 10; i++) {
		sim->step(0.01f);  // 10ms time step
		cout << "Step " << (i+1) << " completed" << endl;
	}
	
	cout << "Simulation completed successfully!" << endl;
	
	// Clean up
	delete sim;
	
	return 0;
}