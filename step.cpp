#include "Cosserat.h"
#include <algorithm>
#include <cmath>

void Sim::step(float h) {
	float temp = maxH;
	maxH = h;
	advance(h);
	maxH = temp;
}

float Sim::advance(float h) {
	if (h <= 0) return 0;

	int steps = std::max(1, (int)std::ceil(h / maxH));
	meta.lastH = meta.h;
	meta.h = h / steps;

	for (int s = 0; s < steps; s++, stepCounter++) {
		startIterate();

		for (int itr = 0; itr < meta.numItr; itr++)
			iterate();
			endIterate();
		meta.time += meta.h;
	}

	// Perform breaking
	// destroyByStrainMagnitude(meta.segStrainThreshold, meta.angleStrainThreshold);
	return h;
}