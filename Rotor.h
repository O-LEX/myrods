#pragma once

#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <cmath>
#include <cstdio>

using namespace glm;

struct Rotor {
	float x, y, z, w;

	// Convenience getters for quaternion representation
	glm::vec3 q() const { return glm::vec3(x, y, z); }
	glm::vec4 v() const { return glm::vec4(x, y, z, w); }

	// Helper function to get length squared
	static float length2(const glm::vec3& v) {
		return dot(v, v);
	}

	// Helper function for inverse square root
	static float inversesqrt(float x) {
		return 1.0f / sqrt(x);
	}

	// Helper function to get orthogonal basis
	static glm::vec3 orthoBasisX(const glm::vec3& v) {
		glm::vec3 abs_v = abs(v);
		if (abs_v.x < abs_v.y && abs_v.x < abs_v.z) {
			return glm::vec3(1, 0, 0);
		} else if (abs_v.y < abs_v.z) {
			return glm::vec3(0, 1, 0);
		} else {
			return glm::vec3(0, 0, 1);
		}
	}

	// Helper function for cross product matrix
	static mat3 crossMatrix(const glm::vec3& v) {
		return mat3(
			0, v.z, -v.y,
			-v.z, 0, v.x,
			v.y, -v.x, 0
		);
	}

	// Helper function for outer product
	static mat3 abT(const glm::vec3& a, const glm::vec3& b) {
		return mat3(
			a.x * b.x, a.x * b.y, a.x * b.z,
			a.y * b.x, a.y * b.y, a.y * b.z,
			a.z * b.x, a.z * b.y, a.z * b.z
		);
	}

	// Helper function for fractional part
	static float fract(float x) {
		return x - floor(x);
	}

	// Create a quaternion from an angle (in radians) and rotation axis
	static Rotor angleAxis(float rad, glm::vec3 axis) {
		rad *= 0.5f;
		glm::vec3 rotPart = sin(rad) * axis;
		return Rotor(rotPart.x, rotPart.y, rotPart.z, cos(rad));
	}

	// Create a quaternion from an angle (in degrees) and rotation axis
	static Rotor angleAxisDeg(float deg, glm::vec3 axis) {
		deg *= 0.00872664625997165f;
		glm::vec3 rotPart = sin(deg) * axis;
		return Rotor(rotPart.x, rotPart.y, rotPart.z, cos(deg));
	}

	// Create a quaternion from euler angles in radians
	static Rotor eulerAngles(glm::vec3 rad) {
		rad *= 0.5f;
		glm::vec3 c = cos(rad);
		glm::vec3 s = sin(rad);
		return Rotor(0, 0, s.z, c.z) * Rotor(0, s.y, 0, c.y) * Rotor(s.x, 0, 0, c.x);
	}

	// Create a quaternion from euler angles in radians
	static Rotor eulerAngles(float x, float y, float z) {
		return eulerAngles(glm::vec3(x, y, z));
	}

	// Create a quaternion from euler angles in degrees
	static Rotor eulerAnglesDeg(glm::vec3 deg) {
		return eulerAngles(deg * 0.0174532925199432958f);
	}

	// Create a quaternion from euler angles in degrees
	static Rotor eulerAnglesDeg(float x, float y, float z) {
		return eulerAnglesDeg(glm::vec3(x, y, z));
	}

	static Rotor fromTo(glm::vec3 from, glm::vec3 to) {
		glm::vec3 h = (from + to) * 0.5f;
		float l = length2(h);
		if (l > 0) h *= inversesqrt(l);
		else h = orthoBasisX(from);

		glm::vec3 rotPart = cross(from, h);
		return Rotor(rotPart.x, rotPart.y, rotPart.z, dot(from, h));
	}

	// Returns the multiplicative identity rotor
	static Rotor identity() {
		return Rotor();
	}

	// Constructors
	Rotor(float x, float y = 0, float z = 0, float w = 1) : x(x), y(y), z(z), w(w) {}
	Rotor(glm::vec3 q, float w = 0) : x(q.x), y(q.y), z(q.z), w(w) {}
	Rotor(glm::vec4 v) : x(v.x), y(v.y), z(v.z), w(v.w) {}
	Rotor() : x(0), y(0), z(0), w(1) {}

	Rotor(const Rotor& other) : x(other.x), y(other.y), z(other.z), w(other.w) {}

	Rotor& operator=(const Rotor& rhs) {
		x = rhs.x; y = rhs.y; z = rhs.z; w = rhs.w;
		return *this;
	}

	// Get the multiplicative inverse
	Rotor inverse() const {
		return Rotor(-x, -y, -z, w);
	}

	Rotor operator- () const {
		return inverse();
	}

	// Rotate a vector by this rotor
	glm::vec3 rotate(glm::vec3 v) const {
		// Calculate v * ab
		glm::vec3 quat = q();
		glm::vec3 a = w * v + cross(quat, v);	// The vector
		float c = dot(v, quat);					// The trivector

		// Calculate (w - q) * (a + c). Ignoring the scaler-trivector parts
		return w * a						// The scaler-vector product
			+ cross(quat, a)				// The bivector-vector product
			+ c * quat;						// The bivector-trivector product
	}

	mat3 matrix() {
		glm::vec3 quat = q();
		mat3 cm = crossMatrix(quat);
		return abT(quat, quat) + mat3(w * w) + 2.0f * w * cm + cm * cm;
	}

	static Rotor fromMatrix(mat3 m) {
		Rotor q;
		float t;
		if (m[2][2] < 0) {
			if (m[0][0] > m[1][1]) {
				t = 1 + m[0][0] - m[1][1] - m[2][2];
				q = Rotor(t, m[1][0] + m[0][1], m[0][2] + m[2][0], m[2][1] - m[1][2]);
			}
			else {
				t = 1 - m[0][0] + m[1][1] - m[2][2];
				q = Rotor(m[1][0] + m[0][1], t, m[2][1] + m[1][2], m[0][2] - m[2][0]);
			}
		}
		else {
			if (m[0][0] < -m[1][1]) {
				t = 1 - m[0][0] - m[1][1] + m[2][2];
				q = Rotor(m[0][2] + m[2][0], m[2][1] + m[1][2], t, m[1][0] - m[0][1]);
			}
			else {
				t = 1 + m[0][0] + m[1][1] + m[2][2];
				q = Rotor(m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1], t);
			}
		}

		glm::vec4 qv = q.v();
		return Rotor(((0.5f / sqrt(t)) * qv)).inverse();
	}

	// Get the euler angle in radians
	glm::vec3 euler() {
		glm::vec3 quat = q();
		return glm::vec3(
			atan2(2 * (w * quat.x + quat.y * quat.z), 1 - 2 * (quat.x * quat.x + quat.y * quat.y)),
			asin(2 * (w * quat.y - quat.x * quat.z)),
			atan2(2 * (w * quat.z + quat.x * quat.y), 1 - 2 * (quat.y * quat.y + quat.z * quat.z))
		);
	}

	// Get the euler angle in degrees
	glm::vec3 eulerDeg() {
		return euler() * 57.29577951308232f;
	}

	// Returns both the axis and rotation angle in radians
	glm::vec3 axis(float& angle) {
		glm::vec3 quat = q();
		float l = length(quat);
		if (l == 0) {
			angle = 0;
			return glm::vec3(1, 0, 0);
		}

		angle = 2 * atan2(l, w);
		return quat / l;
	}

	// Returns the axis of rotation
	glm::vec3 axis() { float a; return axis(a); }

	// Returns both the axis and rotation angle in degrees
	glm::vec3 axisDeg(float& angle) {
		glm::vec3 a = axis(angle);
		angle *= 57.29577951308232f;
		return a;
	}

	// Returns the angle of rotation in radians
	float angle() { float a; axis(a); return a; }

	// Returns the angle of rotation in degrees
	float angleDeg() { float a; axis(a); return a * 57.29577951308232f; }

	friend glm::vec3 operator*(Rotor lhs, const glm::vec3& rhs) {
		return lhs.rotate(rhs);
	}

	friend Rotor operator*(Rotor lhs, const Rotor& rhs) {
		glm::vec3 lq = lhs.q();
		glm::vec3 rq = rhs.q();
		glm::vec3 resultQ = lhs.w * rq + rhs.w * lq + cross(lq, rq);
		return Rotor(resultQ.x, resultQ.y, resultQ.z, lhs.w * rhs.w - dot(lq, rq));
	}

	Rotor& operator+=(const Rotor& rhs) {
		x += rhs.x; y += rhs.y; z += rhs.z; w += rhs.w;
		return *this;
	}

	friend Rotor operator+(Rotor lhs, const Rotor& rhs) {
		return Rotor(lhs.x + rhs.x, lhs.y + rhs.y, lhs.z + rhs.z, lhs.w + rhs.w);
	}

	friend Rotor operator*(float lhs, const Rotor& rhs) {
		if (rhs.w == 1) return Rotor();
		float na = lhs * acos(rhs.w);	// New angle
		float nw = cos(na);				// New cosine
		glm::vec3 rq = rhs.q();
		float s = sqrt((1 - nw * nw) / length2(rq));
		if (fract(na * 0.1591549430918954f) > 0.5f) s = -s;
		glm::vec3 resultQ = rq * s;
		return Rotor(resultQ.x, resultQ.y, resultQ.z, nw);
	}

	// Gets the vec4 repersentation laid out in { y^z, z^x, x^y, scaler }
	explicit operator glm::vec4() const {
		return glm::vec4(x, y, z, w);
	}

	float& operator[](std::size_t idx) {
		return (&x)[idx];
	}
};

// mix rotors a to b from t=[0, 1] (unclamped)
inline Rotor mix(Rotor a, Rotor b, float t) {
	return (t * (b * a.inverse())) * a;
}

inline float dot(Rotor a, Rotor b) {
	return glm::dot(a.v(), b.v());
}

inline Rotor normalize(Rotor a) {
	return Rotor(glm::normalize(a.v()));
}

// Projects x onto the constraint q*e = d
inline Rotor projectRotor(Rotor x, glm::vec3 e, glm::vec3 d) {
	auto q = Rotor::fromTo(e, d);
	auto qp = q.inverse() * x;
	qp.y = qp.z = 0;
	return q * normalize(qp);
}

// Global length2 function for compatibility
float length2(const glm::vec3& v) {
	return dot(v, v);
}

void print(Rotor v, const char* format = "%.4f") {
	printf("{");
	for (int i = 0; i < 4; i++) {
		printf(format, v[i]);
		if (i != 3) printf(", ");
	}
	glm::vec4 vec4_v = v.v();
	if (abs(dot(glm::vec3(vec4_v.x, vec4_v.y, vec4_v.z), glm::vec3(vec4_v.x, vec4_v.y, vec4_v.z)) - 1) < 1e-3f) {
		printf("}, euler: {");
		auto a = v.eulerDeg();
		for (int i = 0; i < 3; i++) {
			printf(format, a[i]);
			if (i != 2) printf(", ");
		}
		printf("} deg\n");
	}
	else
		printf("}\n");
}