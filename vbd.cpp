#include "Cosserat.h"

void Sim::iterateVertVBD() {
	const float h = meta.h;
	const float damping = meta.damping / h;
	const bool proportionalDamping = meta.useProportionalDamping;

#pragma omp parallel for if(multithreaded) schedule(dynamic, COSSERAT_THREAD_BATCH)
	for (int tid = 0; tid < verts.size(); tid++) {
		// Linear change
		auto v0 = verts[tid];

		if (v0.invMass > 0) {
			// Hessian H but we only track the diagonal
			float H = 1 / (v0.invMass * h * h);
			// vel has been overwritten to contain y - pos
			Eigen::Vector3d dx = dxs[tid];
			Eigen::Vector3d f = (1 / (h * h * v0.invMass)) * (vels[tid] - dx);

			// Cosserat stretching energy
			const int start = vertSegIndices[tid];
			const int end = vertSegIndices[tid + 1];
			for (int s = start; s < end; s++) {
				int segId = vertSegIds[s];
				auto seg = segs[segId];

				int oid = (seg.i(0) == tid) ? seg.i(1) : seg.i(0);
				auto p1 = verts[oid].pos;
				auto p1dx = dxs[oid];

				float invl = 1 / seg.l;
				float order = (seg.i(0) == tid) ? 1 : -1;
				Eigen::Vector3d c = ((p1 - v0.pos) + (p1dx - dx)) * (order * invl) - seg.q * Eigen::Vector3d(1, 0, 0);

				float k = abs(seg.kss) * invl;
				float d = k * invl;
				float damp = damping * (proportionalDamping ? d : invl);
				f += order * k * c - damp * dx;
				H += d + damp;
			}

			// Local solve
			Eigen::Vector3d delta = f * (1 / H);
			dx += delta;

			dxs[tid] = dx;
		}
	}
}