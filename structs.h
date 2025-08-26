#pragma once
#include <Eigen/Dense>
#include <Eigen/Geometry>

struct Seg {
	Eigen::Quaterniond q;
	Eigen::Vector2i i;
	float kss;		// Stretch stiffness. Negative if pinned.
	float l;
};

struct Vert {
	Eigen::Vector3d pos;
	float invMass;
};

struct RestAngle {
	Eigen::Quaterniond qRest;	// qRest = q0^-1 * q1
	Eigen::Vector2i i;		// Segment ids
	float kbt;		// Bending stiffness
};

struct MetaData {
	/// Simulation parameters
	float h = 1 / 120.f;	// Current time step size
	Eigen::Vector3d gravity;			// Gravity
	float damping = 1e-7;	// Damping
	float drag = 0.1;		// Drag

	float mu = 0.2;			// Friction
	float radius = 0.01f;	// Rod radius

	int useProportionalDamping = 1;	// If enabled, segments of all stiffnesses will have the same effective damping
	int numItr = 4;			// Number of iterations per step
	float lastH;			// Last time step size
	float time = 0;			// Current time

	float segStrainThreshold = INFINITY;	// Strain threshold for segment destruction
	float angleStrainThreshold = INFINITY;	// Strain threshold for angle destruction
};
