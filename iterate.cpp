#include "Cosserat.h"
#include <algorithm>

void Sim::startIterate() {
	const float h = meta.h;
	const float invLastH = 1 / meta.lastH;
	const Eigen::Vector3d g = meta.gravity;

#pragma omp parallel for if(multithreaded) schedule(static, COSSERAT_THREAD_BATCH_STATIC)
	for (int tid = 0; tid < verts.size(); tid++) {
		auto vel = vels[tid];
		Eigen::Vector3d dx = vel * h;
		Eigen::Vector3d y = dx;

		float invMass = verts[tid].invMass;
		if (invMass > 0) {
			Eigen::Vector3d aExt = g;
			if (externalForce)
				aExt += externalForce(this, verts[tid], meta.time) * invMass;

			y += (h * h) * aExt;

			double ae2 = aExt.squaredNorm();
			if (ae2 > 0) {
				Eigen::Vector3d a = (vel - lastVels[tid]) * invLastH;
				float s = std::clamp((a.dot(aExt)) / ae2, 0.0, 1.0);
				dx += (h * h * s) * aExt;
			}
		}

		lastVels[tid] = vel;
		vels[tid] = y;
		dxs[tid] = dx;
	}
}

void Sim::endIterate() {
	const float h = meta.h;
	const float invH = 1 / h;

#pragma omp parallel for if(multithreaded) schedule(static, COSSERAT_THREAD_BATCH_STATIC)
	for (int tid = 0; tid < verts.size(); tid++) {
		Eigen::Vector3d dx = dxs[tid];
		if (verts[tid].invMass > 0)
			vels[tid] = dx * (invH * (1 - meta.drag * h));
		else
			vels[tid] = dx * invH;
		verts[tid].pos += dx;
	}
}

void Sim::iterate() {
	iterateVertVBD();
	iterateSegLambda();
}