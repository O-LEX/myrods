#include "Sim.h"
#include <iostream>
#include <cstdio>

using namespace std;

void cantilever(Sim& sim) {
	const int numSegs = 10;
	const float segLen = 0.1f;

	for (int i = 0; i <= numSegs; i++)
		sim.addVertex(Eigen::Vector3d(i * segLen, 0, 0));

	for (int i = 0; i < numSegs; i++)
		sim.addSegment(Eigen::Vector2i(i, i + 1));

	for (int i = 0; i < numSegs - 1; i++)
		sim.addRestAngle(Eigen::Vector2i(i, i + 1), 4.f);

	sim.pinVertex(0);
	sim.pinSegment(0);

	sim.meshHeightLen = 0.1f * segLen;
	sim.meshRadialSegs = 16;
	sim.meta.drag = 3.0f;
}

void slinky(Sim& sim) {
	const Eigen::Vector3d teapotPoints[] = {
		Eigen::Vector3d(0, 28, 0), Eigen::Vector3d(2, 21, 0), Eigen::Vector3d(7, 19, 0), Eigen::Vector3d(12, 18, 0), Eigen::Vector3d(20, 18, 0),
		Eigen::Vector3d(29, 18, 0), Eigen::Vector3d(31, 13, 0), Eigen::Vector3d(39, 13, 0), Eigen::Vector3d(48, 11, 0), Eigen::Vector3d(55, 8, 0),
		Eigen::Vector3d(52, 3, 0), Eigen::Vector3d(59, 1, 0), Eigen::Vector3d(66, 3, 0), Eigen::Vector3d(63, 9, 0), Eigen::Vector3d(72, 11, 0),
		Eigen::Vector3d(80, 13, 0), Eigen::Vector3d(88, 14, 0), Eigen::Vector3d(93, 22, 0), Eigen::Vector3d(95, 28, 0), Eigen::Vector3d(98, 34, 0),
		Eigen::Vector3d(104, 31, 0), Eigen::Vector3d(108, 26, 0), Eigen::Vector3d(109, 20, 0), Eigen::Vector3d(115, 14, 0), Eigen::Vector3d(126, 14, 0),
		Eigen::Vector3d(119, 19, 0), Eigen::Vector3d(115, 25, 0), Eigen::Vector3d(113, 32, 0), Eigen::Vector3d(111, 39, 0), Eigen::Vector3d(106, 45, 0),
		Eigen::Vector3d(98, 50, 0), Eigen::Vector3d(93, 56, 0), Eigen::Vector3d(86, 61, 0), Eigen::Vector3d(77, 62, 0), Eigen::Vector3d(67, 62, 0),
		Eigen::Vector3d(55, 62, 0), Eigen::Vector3d(43, 62, 0), Eigen::Vector3d(31, 61, 0), Eigen::Vector3d(25, 56, 0), Eigen::Vector3d(21, 50, 0),
		Eigen::Vector3d(12, 46, 0), Eigen::Vector3d(6, 41, 0), Eigen::Vector3d(3, 36, 0)
	};

	const int numSegs = 32 * COSSERAT_THREAD_BATCH;
	const float pitch = 0.1f;
	const float scale = 5e-3f;
	const float density = 0.15f;
	const float kss = 1e3f;
	const float kbt = 1e3f;

	constexpr int numPoints = sizeof(teapotPoints) / sizeof(Eigen::Vector3d);
	float totalLen = 0;
	for (int i = 0; i < numPoints; i++)
		totalLen += (teapotPoints[i] - teapotPoints[(i + 1) % numPoints]).norm();

	float ts[numPoints] = { 0 };
	float runningLen = 0;
	for (int i = 0; i < numPoints; i++) {
		ts[i] = runningLen / totalLen;
		runningLen += (teapotPoints[i] - teapotPoints[(i + 1) % numPoints]).norm();
	}

	for (int i = 0; i <= numSegs; i++) {
		float y = (i / numPoints + ts[i % numPoints]) * pitch;
		Eigen::Vector3d point = teapotPoints[i % numPoints] * scale;
		point.y() = -point.y();
		sim.addVertex(Eigen::Vector3d(point.x(), point.y(), y));
	}

	for (int i = 0; i < numSegs; i++)
		sim.addSegment(Eigen::Vector2i(i, i + 1), kss, density);

	for (int i = 0; i < numSegs - 1; i++)
		sim.addRestAngle(Eigen::Vector2i(i, i + 1), kbt);

	sim.pinVertex(0);
	sim.pinSegment(0);
	sim.pinVertex(numSegs);
	sim.pinSegment(numSegs - 1);

	sim.maxH = 3e-4f;
	sim.meta.numItr = 8;
	sim.meta.damping = 5e-8f;
	sim.meta.drag = 0;
	sim.renderRadius = scale * 0.4f * totalLen / numPoints;
}

void initScene(Sim& sim) {
	// cantilever(sim);
	slinky(sim);
	sim.init();
	
	cout << "Simulation initialized successfully!" << endl;
	cout << "Number of vertices: " << sim.verts.size() << endl;
	cout << "Number of segments: " << sim.segs.size() << endl;
	cout << "Number of rest angles: " << sim.restAngles.size() << endl;
}

int main(int argc, char** argv) {
	cout << "Starting simulation..." << endl;
	
	Sim sim;
	initScene(sim);
	
	// Export initial state
	sim.exportToVTK("frame_0000.vtk");

	for (int i = 0; i < 2000; i++) {
		sim.advance(1.f / 30.f);
		
		char filename[50];
		sprintf(filename, "frame_%04d.vtk", i);
		sim.exportToVTK(filename);
		
		cout << "Frame " << i << endl;
	}
	
	cout << "Simulation completed!" << endl;
	
	return 0;
}