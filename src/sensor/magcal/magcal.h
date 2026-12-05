/*
	SlimeVR Code is placed under the MIT license
	Copyright (c) 2026 puppy sky (OstlerDev) & SlimeVR Contributors

	Permission is hereby granted, free of charge, to any person obtaining a copy
	of this software and associated documentation files (the "Software"), to deal
	in the Software without restriction, including without limitation the rights
	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
	copies of the Software, and to permit persons to whom the Software is
	furnished to do so, subject to the following conditions:

	The above copyright notice and this permission notice shall be included in
	all copies or substantial portions of the Software.

	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
	THE SOFTWARE.
*/
#ifndef SLIMENRF_SENSOR_MAGCAL
#define SLIMENRF_SENSOR_MAGCAL

#include <stdbool.h>
#include <stdint.h>

/*
 * Runtime (online) magnetometer calibration.
 *
 * Based on the online calibrator from the SlimeVR ESP firmware
 * (MagCalibrator by puppy sky / OstlerDev, MIT). A point cloud of well spread
 * samples is maintained during normal use and a sphere is continuously fitted
 * to it, giving a hard iron offset and a field radius. The calibration in use
 * ("best") is only replaced by a new fit ("candidate") once the candidate has
 * proven itself to be healthier on live data.
 *
 * All samples are in microtesla. Not thread safe, call from one thread only.
 */

/* Number of points kept in the point cloud */
#define MAGCAL_SAMPLES 64

struct magcal_calibration {
	float bias[3]; // hard iron offset (uT)
	float radius; // field strength (uT)
};

struct magcal_status {
	bool has_calibration; // a calibration is being applied to samples
	bool healthy; // calibration has been healthy for long enough to use for fusion
	bool hardened; // candidate solver is rejecting deviating points
	bool collecting; // startup delay has passed, point cloud is being updated
	float active_health; // 0-1
	float candidate_health; // 0-1
	int points; // filled slots in point cloud
	int improvements; // points replaced since start
	struct magcal_calibration best;
	struct magcal_calibration candidate;
};

/* Reset all state. rate_hz is the expected rate that samples will be provided. */
void magcal_init(float rate_hz, int64_t now_ms);

/* Load a previously stored calibration, radius <= 0 clears the calibration. */
void magcal_set_calibration(const float bias[3], float radius);

/* Returns false if there is no calibration yet. */
bool magcal_get_calibration(struct magcal_calibration *cal);

/* Incremented every time the calibration in use is replaced. */
uint32_t magcal_get_revision(void);

/*
 * Provide a raw sample, which is used to update the calibration, and is then
 * corrected in place with the calibration in use. mag_disturbed is the
 * magnetic disturbance state from fusion.
 */
void magcal_process(float m[3], int64_t now_ms, bool mag_disturbed);

/* True if the calibration is trusted, fusion should ignore the magnetometer otherwise. */
bool magcal_is_healthy(void);

/* True once fusion has reported an undisturbed magnetic field at least once. */
bool magcal_fusion_ready(void);

void magcal_get_status(struct magcal_status *status);

#endif
