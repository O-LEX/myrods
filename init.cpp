#include "Cosserat.h"
#include <stdexcept>

void Sim::addVertex(Eigen::Vector3d pos) {
	Vert v;
	v.pos = pos;
	v.invMass = std::numeric_limits<float>::infinity();
	vels.push_back(Eigen::Vector3d::Zero());
	verts.push_back(v);
	vertexLastSegment.push_back(-1);
}

void Sim::addSegment(Eigen::Vector2i i, float kss, float density) {
	if (i(0) < 0 || i(0) >= verts.size() ||
		i(1) < 0 || i(1) >= verts.size())
		throw std::invalid_argument("Segment vertex index out of bounds");

	Seg s;
	s.i = i;

	Eigen::Vector3d dir = verts[i(1)].pos - verts[i(0)].pos;
	s.l = dir.norm();
	if (s.l <= 0) throw std::invalid_argument("Invalid segment length");

	s.q = Eigen::Quaterniond::FromTwoVectors(Eigen::Vector3d(1, 0, 0), dir.normalized());
	s.kss = kss * s.l;

	// Minimize twisting
	if (vertexLastSegment[i(0)] >= 0) {
		auto lastSeg = segs[vertexLastSegment[i(0)]];
		auto t = s.q.inverse() * lastSeg.q;
		if (t.x() != 0 || t.w() != 0) {
			// Create quaternion with only x and w components
			Eigen::Quaterniond tNorm(t.w(), t.x(), 0, 0);
			tNorm.normalize();
			s.q = s.q * tNorm;
		}
	}
	else if (vertexLastSegment[i(1)] >= 0) {
		auto lastSeg = segs[vertexLastSegment[i(1)]];
		auto t = s.q.inverse() * lastSeg.q;
		if (t.x() != 0 || t.w() != 0) {
			// Create quaternion with only x and w components
			Eigen::Quaterniond tNorm(t.w(), t.x(), 0, 0);
			tNorm.normalize();
			s.q = s.q * tNorm;
		}
	}

	vertexLastSegment[i(0)] = segs.size();
	vertexLastSegment[i(1)] = segs.size();

	segs.push_back(s);

	const float m = 0.5f * density * s.l;
	if (verts[i(0)].invMass > 0) verts[i(0)].invMass = 1 / (1 / verts[i(0)].invMass + m);
	if (verts[i(1)].invMass > 0) verts[i(1)].invMass = 1 / (1 / verts[i(1)].invMass + m);
}

void Sim::addRestAngle(Eigen::Vector2i i, float kbt) {
	if (i(0) < 0 || i(0) >= segs.size() ||
		i(1) < 0 || i(1) >= segs.size())
		throw std::invalid_argument("Angle segment index out of bounds");
	if (i(0) == i(1)) throw std::invalid_argument("Angle segment indices are the same");

	RestAngle ra;
	ra.i = i;
	ra.qRest = segs[i(0)].q.inverse() * segs[i(1)].q;
	ra.kbt = 4 * kbt / (0.5f * (segs[i(0)].l + segs[i(1)].l));
	restAngles.push_back(ra);
}

void Sim::pinVertex(int i) {
	if (i < 0 || i >= verts.size())
		throw std::invalid_argument("Vertex index out of bounds");
	verts[i].invMass = 0;
}

void Sim::pinSegment(int i) {
	if (i < 0 || i >= segs.size())
		throw std::invalid_argument("Segment index out of bounds");
	segs[i].kss = -abs(segs[i].kss);
}

void Sim::init() {
	// Initialize vertex-segment indices
	vector<int> counts(verts.size() + 1, 0);
	for (auto& seg : segs) {
		counts[seg.i(0)]++;
		counts[seg.i(1)]++;
	}

	int runningSum = 0;
	vertSegIndices.resize(verts.size() + 1);
	for (size_t i = 0; i < vertSegIndices.size(); i++) {
		vertSegIndices[i] = runningSum;
		runningSum += counts[i];
		counts[i] = 0;
	}

	vertSegIds.resize(runningSum);
	for (size_t i = 0; i < segs.size(); i++) {
		Eigen::Vector2i ind = segs[i].i;
		vertSegIds[vertSegIndices[ind(0)] + counts[ind(0)]++] = i;
		vertSegIds[vertSegIndices[ind(1)] + counts[ind(1)]++] = i;
	}

	// Initialize segment-rest angle indices
	counts.resize(segs.size() + 1);
	for (int& c : counts) c = 0;
	for (auto& ra : restAngles) {
		counts[ra.i(0)]++;
		counts[ra.i(1)]++;
	}

	runningSum = 0;
	segAngleIndices.resize(segs.size() + 1);
	for (size_t i = 0; i < segAngleIndices.size(); i++) {
		segAngleIndices[i] = runningSum;
		runningSum += counts[i];
		counts[i] = 0;
	}

	segAngleIds.resize(runningSum);
	for (size_t i = 0; i < restAngles.size(); i++) {
		Eigen::Vector2i ind = restAngles[i].i;
		segAngleIds[segAngleIndices[ind(0)] + counts[ind(0)]++] = i;
		segAngleIds[segAngleIndices[ind(1)] + counts[ind(1)]++] = i;
	}

	// Init memory
	vertexLastSegment.clear();
	lastVels.resize(verts.size(), Eigen::Vector3d::Zero());

	dxs.resize(verts.size(), Eigen::Vector3d::Zero());

	// Enable multithreading if there are enough segments
	if (segs.size() > COSSERAT_THREAD_BATCH * 2)
		multithreaded = true;
}

Sim::Sim() {
	meta.gravity = Eigen::Vector3d(0, -9.8, 0);
}

Sim::~Sim() {
}
