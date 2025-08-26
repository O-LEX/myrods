#include "Cosserat.h"

void Sim::iterateSegLambda() {
#pragma omp parallel for if(multithreaded) schedule(dynamic, COSSERAT_THREAD_BATCH)
	for (int tid = 0; tid < segs.size(); tid++) {
		Seg seg = segs[tid];

		if (seg.kss < 0) continue;

		const Eigen::Vector3d v0 = verts[seg.i(0)].pos;
		const Eigen::Vector3d dx = dxs[seg.i(0)];
		const Eigen::Vector3d p1 = verts[seg.i(1)].pos;
		const Eigen::Vector3d p1dx = dxs[seg.i(1)];
		const Eigen::Vector3d v = (-2 * seg.kss / seg.l) * ((p1 - v0) + (p1dx - dx));

		Eigen::Vector4d b = Eigen::Vector4d::Zero();

		// Angle matching energy.
		const int start = segAngleIndices[tid];
		const int end = segAngleIndices[tid + 1];
		for (int s = start; s < end; s++) {
			int angId = segAngleIds[s];
			RestAngle ang = restAngles[angId];

			const int oid = (ang.i(0) == tid) ? ang.i(1) : ang.i(0);
			const auto oq = segs[oid].q;
			auto qq = oq.inverse() * seg.q;
			if (ang.i(0) == tid) qq = qq.inverse();

			// Convert quaternions to vec4 for dot product
			Eigen::Vector4d qq_vec(qq.x(), qq.y(), qq.z(), qq.w());
			Eigen::Vector4d qRest_vec(ang.qRest.x(), ang.qRest.y(), ang.qRest.z(), ang.qRest.w());
			float phi = (qq_vec.dot(qRest_vec) > 0) ? 1 : -1;

			if (ang.i(0) == tid) ang.qRest = ang.qRest.inverse();
			auto product = oq * ang.qRest;
			Eigen::Vector4d product_vec(product.x(), product.y(), product.z(), product.w());
			b += (ang.kbt * phi) * product_vec;
		}

		if (start == end) {
			// Create quaternion to rotate from (1,0,0) to normalize(-v)
			Eigen::Vector3d from(1, 0, 0);
			Eigen::Vector3d to = (-v).normalized();
			seg.q = Eigen::Quaterniond::FromTwoVectors(from, to);
		} else {
			double lambda = v.norm() + b.norm();
			// Simplified approach: create quaternion from normalized vector combination
			Eigen::Vector3d combinedVec = v.normalized() + b.head<3>().normalized();
			if (combinedVec.norm() > 1e-6) {
				combinedVec.normalize();
				seg.q = Eigen::Quaterniond::FromTwoVectors(Eigen::Vector3d(1, 0, 0), combinedVec);
			} else {
				seg.q = Eigen::Quaterniond::Identity();
			}
		}
		segs[tid].q = seg.q;
	}
}
