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
#include <math.h>
#include <string.h>

#include "magcal.h"

#if defined(__ZEPHYR__)
#include <zephyr/logging/log.h>
LOG_MODULE_REGISTER(magcal, LOG_LEVEL_INF);
#elif defined(MAGCAL_TEST_LOG)
#include <stdio.h>
#define LOG_INF(...) do { printf(__VA_ARGS__); printf("\n"); } while (0)
#define LOG_DBG(...) do { } while (0)
#else
#define LOG_INF(...) do { } while (0)
#define LOG_DBG(...) do { } while (0)
#endif

#define N MAGCAL_SAMPLES

/*
 * Tuning. Values follow the ESP implementation, which is tuned for samples in
 * uT at 100Hz. Parameters that count samples are scaled by the sample rate in
 * magcal_init(). Distances are squared distances (uT^2).
 */

/* Initial health of a stored calibration, higher values speed up the warmup of stored calibrations */
#define START_HEALTH 0.4f
/* Time constant of the rolling health, as seconds of samples with movement */
#define HEALTH_WINDOW_S 5.0f
/* How much movement between samples at 100Hz is required for a sample to affect health */
#define HEALTH_MOVEMENT_THRESHOLD 3.0f
/* Health required for the calibration to be used for fusion */
#define HEALTHY_THRESHOLD 0.8f
/* How long the calibration must stay above the threshold before it is used for fusion */
#define HEALTHY_DURATION_MS (15 * 1000)

/* Delay on startup before points are collected */
#define STARTUP_COLLECTION_DELAY_MS (120 * 1000)

/* The candidate is hardened (starts rejecting deviating points) after this time, */
#define HARDEN_DELAY_MS (10 * 60 * 1000)
/* or after this many points were improved, */
#define HARDEN_IMPROVEMENT_SAMPLES 125
/* or once the candidate reaches this health. */
#define HARDEN_HEALTH_THRESHOLD 0.6f
/* The candidate radius must be plausible for the geomagnetic field (~25-65uT) */
#define HARDEN_RADIUS_MIN 20.0f
#define HARDEN_RADIUS_MAX 70.0f
/* How long to let forced replacements settle after hardening before a candidate can be promoted */
#define HARDENING_DURATION_MS (20 * 1000)

/* Rate that samples are tested for the point cloud */
#define SAMPLE_RATE_HZ 20.0f
/* Minimum distance to other points when filling empty slots */
#define MIN_DISTANCE_FRESH_POINTS 5.0f
/* Penalty for deviation from the sphere surface in the trust score, a deviation of 0.05 halves the trust */
#define DEVIATION_SCORE_PENALTY (1.0f / 0.05f)
/* Maximum deviation from the sphere surface for a new point to be accepted */
#define NEW_POINTS_MAX_DEVIATION 0.3f
/* Points in the cloud deviating more than this from the sphere surface are force replaced */
#define FORCE_REMOVE_DEVIATION 0.15f
/* Points this isolated from all others (and from the average) are force replaced */
#define FORCE_REMOVE_MIN_DISTANCE 100.0f
#define FORCE_REMOVE_DISTANCE_MULTIPLIER 5.0f
/* Failed attempts at a forced replacement before part of the point cloud is wiped */
#define FORCE_REMOVE_MAX_RETRIES 100

/* Minimum candidate health for promotion */
#define CANDIDATE_MIN_PROMOTION_HEALTH 0.7f
/* How much healthier than the calibration in use the candidate must be */
#define CANDIDATE_IMPROVEMENT_MINIMUM 0.05f
/* Candidate health penalty after promotion, the next candidate has to prove itself again */
#define CANDIDATE_PROMOTION_PENALTY 0.10f
/* Every nth point is wiped after promotion to force reconvergence */
#define CLEANING_INTERVAL 16
/* Deviation is ignored in the trust score below this candidate health while not hardened */
#define CANDIDATE_TRUST_THRESHOLD 0.7f

/*
 * If the candidate is hardened around a sphere that no longer matches the
 * samples (e.g. hard iron offset has changed), new points are rejected and it
 * can never recover. Restart collection after this many seconds of samples
 * with movement where neither calibration is usable.
 */
#define STALL_RESTART_S 60.0f

/* Minimum interval between sphere fits */
#define SOLVER_THROTTLE_MS 1000

#define STATUS_LOG_INTERVAL_MS (60 * 1000)

static float px[N], py[N], pz[N]; // point cloud, zeroed point is an empty slot
static float min_dist[N]; // distance to nearest other point
static uint8_t nearest[N]; // index of nearest other point
static float trust[N]; // spread weighted by deviation, lowest is replaced first
static float average_distance;

static struct magcal_calibration best, candidate;
static uint32_t revision;

static float active_health, candidate_health;
static float health_alpha;
static float movement_threshold;
static int stall_counter;
static int stall_limit;
static int sample_divider;
static int sample_counter;

static float last_sample[3];
static int64_t start_time;
static int64_t healthy_since;
static int64_t hardened_time;
static int64_t last_solve_time;
static int64_t last_log_time;
static int improvements;
static int force_replace_count;
static bool collecting;
static bool is_healthy;
static bool hardened;
static bool hardening_complete;
static bool force_replacing;
static bool fusion_ready;

static inline bool is_empty(int i)
{
	return px[i] == 0 && py[i] == 0 && pz[i] == 0;
}

static inline bool has_calibration(const struct magcal_calibration *cal)
{
	return cal->bias[0] != 0 || cal->bias[1] != 0 || cal->bias[2] != 0;
}

static inline float dist_sq(float x1, float y1, float z1, float x2, float y2, float z2)
{
	return (x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) + (z1 - z2) * (z1 - z2);
}

// amount of deviation from the sphere surface
static inline float error_amount(float score)
{
	return fabsf(score - 1.0f);
}

static void health_add(float *health, float score)
{
	float sample_health = 1.0f - error_amount(score);
	if (sample_health < 0)
		sample_health = 0;
	*health += health_alpha * (sample_health - *health);
}

// distance of the sample from the center relative to the radius, 0 if there is no calibration
static float score_sample(const float m[3], const struct magcal_calibration *cal)
{
	if (!has_calibration(cal))
		return 0;
	return sqrtf(dist_sq(m[0], m[1], m[2], cal->bias[0], cal->bias[1], cal->bias[2])) / cal->radius;
}

// score of a point in the point cloud against the candidate, 1 is on the surface
static float point_deviation(int i)
{
	float m[3] = {px[i], py[i], pz[i]};
	return score_sample(m, &candidate);
}

static bool check_hardened(int64_t now)
{
	if (hardened)
		return true;
	bool waiting = now - start_time < HARDEN_DELAY_MS && improvements < HARDEN_IMPROVEMENT_SAMPLES && candidate_health < HARDEN_HEALTH_THRESHOLD;
	if (waiting || !(candidate.radius > HARDEN_RADIUS_MIN && candidate.radius < HARDEN_RADIUS_MAX))
		return false;
	LOG_INF("Candidate hardened, improvements: %d, health: %.2f, radius: %.1f", improvements, (double)candidate_health, (double)candidate.radius);
	hardened = true;
	hardened_time = now;
	return true;
}

static bool check_hardening_complete(int64_t now)
{
	if (!hardening_complete && check_hardened(now) && now - hardened_time > HARDENING_DURATION_MS)
		hardening_complete = true;
	return hardening_complete;
}

static float calculate_trust(float spread, float score)
{
	if (!hardened && candidate_health < CANDIDATE_TRUST_THRESHOLD)
		score = 1;
	float deviation_norm = DEVIATION_SCORE_PENALTY * (score - 1.0f);
	return spread / (1.0f + deviation_norm * deviation_norm);
}

static float get_min_distance(const float m[3], int ignore, uint8_t *index)
{
	float min = 1000;
	bool found = false;
	for (int i = 0; i < N; i++)
	{
		if (i == ignore || is_empty(i))
			continue;
		float dist = dist_sq(m[0], m[1], m[2], px[i], py[i], pz[i]);
		if (!found || dist < min)
		{
			min = dist;
			found = true;
			if (index)
				*index = i;
		}
	}
	return min;
}

static void update_average_distance(void)
{
	float sum = 0;
	for (int i = 0; i < N; i++)
		if (!is_empty(i))
			sum += min_dist[i];
	average_distance = sum / N;
}

static void recalculate_point_distance(int i)
{
	float m[3] = {px[i], py[i], pz[i]};
	nearest[i] = i;
	min_dist[i] = get_min_distance(m, i, &nearest[i]);
}

// full recalculation, expensive
static void recalculate_min_distance(void)
{
	for (int i = 0; i < N; i++)
		if (!is_empty(i))
			recalculate_point_distance(i);
	update_average_distance();
}

// update distances after a single point was set, only points that were nearest to the old point need a full search
static void update_min_distance(int changed)
{
	recalculate_point_distance(changed);
	for (int i = 0; i < N; i++)
	{
		if (i == changed || is_empty(i))
			continue;
		if (nearest[i] == changed)
		{
			recalculate_point_distance(i);
			continue;
		}
		float dist = dist_sq(px[i], py[i], pz[i], px[changed], py[changed], pz[changed]);
		if (dist < min_dist[i])
		{
			min_dist[i] = dist;
			nearest[i] = changed;
		}
	}
	update_average_distance();
}

static void recalculate_trust(void)
{
	for (int i = 0; i < N; i++)
	{
		trust[i] = calculate_trust(min_dist[i], point_deviation(i));
	}
}

static int first_empty(void)
{
	for (int i = 0; i < N; i++)
		if (is_empty(i))
			return i;
	return -1;
}

static void clear_point(int i)
{
	px[i] = 0;
	py[i] = 0;
	pz[i] = 0;
	trust[i] = 0;
}

// wipe part of the point cloud to force reconvergence
static void clean_points(void)
{
	for (int i = 0; i < N; i += CLEANING_INTERVAL)
		clear_point(i);
	// only points that were nearest to a removed point need a new search
	for (int i = 0; i < N; i++)
		if (!is_empty(i) && is_empty(nearest[i]))
			recalculate_point_distance(i);
	update_average_distance();
}

/*
 * Find the point that should be replaced next. Isolated points and points
 * deviating from the candidate sphere are likely to have been collected while
 * the magnetometer was disturbed and are force replaced, otherwise the least
 * trusted point is returned.
 */
static int get_worst_sample(void)
{
	int most_isolated = 0;
	int least_trusted = 0;
	int most_deviated = 0;
	float worst_error = error_amount(point_deviation(0));
	for (int i = 1; i < N; i++)
	{
		if (min_dist[i] > min_dist[most_isolated])
			most_isolated = i;
		if (trust[i] < trust[least_trusted])
			least_trusted = i;
		float error = error_amount(point_deviation(i));
		if (error > worst_error)
		{
			worst_error = error;
			most_deviated = i;
		}
	}

	if (min_dist[most_isolated] > FORCE_REMOVE_MIN_DISTANCE && min_dist[most_isolated] > average_distance * FORCE_REMOVE_DISTANCE_MULTIPLIER)
	{
		LOG_DBG("Force replacing isolated point %d, distance: %.2f, average: %.2f", most_isolated, (double)min_dist[most_isolated], (double)average_distance);
		trust[most_isolated] = 0;
		force_replace_count++;
		force_replacing = true;
		return most_isolated;
	}
	if (hardened && worst_error > FORCE_REMOVE_DEVIATION)
	{
		LOG_DBG("Force replacing deviated point %d, error: %.4f", most_deviated, (double)worst_error);
		trust[most_deviated] = 0;
		force_replace_count++;
		force_replacing = true;
		return most_deviated;
	}
	force_replacing = false;
	return least_trusted;
}

/*
 * Least squares sphere fit, as the 4 parameter solver of the Freescale/NXP
 * sensor fusion library: |B|^2 = 2V.B + (R^2 - |V|^2) is linear in beta,
 * solve (X^T.X).beta = X^T.Y with X = [Bx By Bz 1], Y = |B|^2
 */
static bool solve_sphere(struct magcal_calibration *cal)
{
	float offset[3] = {0};
	int count = 0;
	for (int i = 0; i < N; i++)
	{
		if (is_empty(i))
			continue;
		offset[0] += px[i];
		offset[1] += py[i];
		offset[2] += pz[i];
		count++;
	}
	if (count < 8)
		return false;
	// remove the mean, large hard iron offsets would otherwise cost precision
	for (int i = 0; i < 3; i++)
		offset[i] /= count;

	float a[4][5] = {0}; // augmented [X^T.X | X^T.Y]
	for (int i = 0; i < N; i++)
	{
		if (is_empty(i))
			continue;
		float x[4] = {px[i] - offset[0], py[i] - offset[1], pz[i] - offset[2], 1};
		float y = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
		for (int j = 0; j < 4; j++)
		{
			for (int k = j; k < 4; k++)
				a[j][k] += x[j] * x[k];
			a[j][4] += x[j] * y;
		}
	}
	for (int j = 1; j < 4; j++)
		for (int k = 0; k < j; k++)
			a[j][k] = a[k][j];

	// gauss-jordan elimination with partial pivoting
	for (int col = 0; col < 4; col++)
	{
		int pivot = col;
		for (int row = col + 1; row < 4; row++)
			if (fabsf(a[row][col]) > fabsf(a[pivot][col]))
				pivot = row;
		if (fabsf(a[pivot][col]) < 1e-6f)
			return false; // singular, points are coplanar
		if (pivot != col)
		{
			for (int k = 0; k < 5; k++)
			{
				float tmp = a[col][k];
				a[col][k] = a[pivot][k];
				a[pivot][k] = tmp;
			}
		}
		float recip = 1.0f / a[col][col];
		for (int k = col; k < 5; k++)
			a[col][k] *= recip;
		for (int row = 0; row < 4; row++)
		{
			if (row == col)
				continue;
			float scale = a[row][col];
			for (int k = col; k < 5; k++)
				a[row][k] -= a[col][k] * scale;
		}
	}

	float v[3] = {0.5f * a[0][4], 0.5f * a[1][4], 0.5f * a[2][4]};
	float radius_sq = a[3][4] + v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
	if (!(radius_sq > 0) || !isfinite(radius_sq))
		return false;

	for (int i = 0; i < 3; i++)
		cal->bias[i] = v[i] + offset[i];
	cal->radius = sqrtf(radius_sq);
	return true;
}

static void run_calibration(int64_t now, bool force)
{
	// points are still adjusted while throttled, the fit is deferred to the next accepted point
	if (!force && now - last_solve_time <= SOLVER_THROTTLE_MS)
		return;
	last_solve_time = now;

	struct magcal_calibration cal;
	if (!solve_sphere(&cal))
	{
		LOG_DBG("Sphere fit failed");
		return;
	}
	candidate = cal;
	LOG_DBG("Candidate: %.2f %.2f %.2f, radius: %.2f", (double)cal.bias[0], (double)cal.bias[1], (double)cal.bias[2], (double)cal.radius);
}

static void promote_candidate(void)
{
	LOG_INF("Promoting candidate, health: %.3f -> %.3f", (double)active_health, (double)candidate_health);
	LOG_INF("Hard iron offset: %.2f %.2f %.2f, radius: %.2f", (double)candidate.bias[0], (double)candidate.bias[1], (double)candidate.bias[2], (double)candidate.radius);
	best = candidate;
	revision++;
	clean_points();
	candidate_health -= CANDIDATE_PROMOTION_PENALTY;
}

static void provide_sample(const float m[3], int64_t now, bool mag_disturbed)
{
	if (!collecting)
		return;
	if (++sample_counter < sample_divider)
		return;
	sample_counter = 0;

	// check if the candidate should replace the calibration in use, before it is changed by a new point
	bool same = has_calibration(&best) && memcmp(&best, &candidate, sizeof(best)) == 0;
	if (!same
		&& candidate_health > CANDIDATE_MIN_PROMOTION_HEALTH
		&& candidate_health - active_health >= CANDIDATE_IMPROVEMENT_MINIMUM
		&& check_hardened(now) && check_hardening_complete(now) && !force_replacing)
		promote_candidate();

	if (!mag_disturbed)
		fusion_ready = true;

	// fill empty slots first, only requiring some spread
	int empty = first_empty();
	float distance = get_min_distance(m, -1, NULL);
	if (empty != -1)
	{
		if (distance < MIN_DISTANCE_FRESH_POINTS)
			return;
		px[empty] = m[0];
		py[empty] = m[1];
		pz[empty] = m[2];
		update_min_distance(empty);
		if (first_empty() == -1)
		{
			run_calibration(now, true);
			recalculate_trust();
		}
		return;
	}

	int worst = get_worst_sample();

	// stuck trying to replace a bad point, wipe it along with part of the point cloud
	if (force_replace_count > FORCE_REMOVE_MAX_RETRIES)
	{
		LOG_INF("Unable to replace deviating point, wiping part of point cloud");
		force_replace_count = 0;
		clear_point(worst);
		clean_points();
		return;
	}

	float score = score_sample(m, &candidate);
	float new_trust = calculate_trust(distance, score);
	bool forced = trust[worst] <= 0;

	// ignore points that deviate from the candidate sphere, unless a bad point has to be replaced
	if (!forced && hardened && error_amount(score) > NEW_POINTS_MAX_DEVIATION)
		return;
	// ignore isolated points
	if (distance > average_distance * FORCE_REMOVE_DISTANCE_MULTIPLIER && distance > FORCE_REMOVE_MIN_DISTANCE)
		return;
	// a forced replacement must not introduce a point that deviates even more
	if (forced && hardened && error_amount(score) > FORCE_REMOVE_DEVIATION && error_amount(score) > error_amount(point_deviation(worst)))
		return;

	if (!forced && new_trust <= trust[worst])
		return;

	LOG_DBG("Replacing point %d, trust: %.4f -> %.4f, score: %.4f", worst, (double)trust[worst], (double)new_trust, (double)score);
	force_replace_count = 0;
	px[worst] = m[0];
	py[worst] = m[1];
	pz[worst] = m[2];
	improvements++;
	update_min_distance(worst);
	recalculate_trust();
	run_calibration(now, false);
}

static void update_healthy(int64_t now)
{
	if (active_health > HEALTHY_THRESHOLD)
	{
		if (!is_healthy && now - healthy_since > HEALTHY_DURATION_MS)
		{
			LOG_INF("Calibration is healthy");
			is_healthy = true;
		}
	}
	else
	{
		if (is_healthy)
			LOG_INF("Calibration is no longer healthy");
		healthy_since = now;
		is_healthy = false;
	}
}

static void restart_collection(int64_t now)
{
	LOG_INF("Calibration is stalled, restarting collection");
	for (int i = 0; i < N; i++)
		clear_point(i);
	average_distance = 0;
	memset(&candidate, 0, sizeof(candidate));
	candidate.radius = 1;
	candidate_health = 0;
	start_time = now - STARTUP_COLLECTION_DELAY_MS;
	improvements = 0;
	force_replace_count = 0;
	stall_counter = 0;
	hardened = false;
	hardening_complete = false;
	force_replacing = false;
}

static int count_points(void)
{
	int count = 0;
	for (int i = 0; i < N; i++)
		if (!is_empty(i))
			count++;
	return count;
}

static void tick(int64_t now)
{
	update_healthy(now);
	check_hardened(now);
	if (!collecting && now - start_time > STARTUP_COLLECTION_DELAY_MS)
	{
		LOG_INF("Collecting points");
		collecting = true;
	}
	if (now - last_log_time > STATUS_LOG_INTERVAL_MS)
	{
		last_log_time = now;
		LOG_DBG("Health: %.3f (healthy: %d), candidate: %.3f, points: %d, improvements: %d", (double)active_health, is_healthy, (double)candidate_health, count_points(), improvements);
		LOG_DBG("Best: %.2f %.2f %.2f, radius: %.2f", (double)best.bias[0], (double)best.bias[1], (double)best.bias[2], (double)best.radius);
		LOG_DBG("Candidate: %.2f %.2f %.2f, radius: %.2f", (double)candidate.bias[0], (double)candidate.bias[1], (double)candidate.bias[2], (double)candidate.radius);
	}
}

void magcal_init(float rate_hz, int64_t now_ms)
{
	if (!(rate_hz > 0))
		rate_hz = 100;

	memset(px, 0, sizeof(px));
	memset(py, 0, sizeof(py));
	memset(pz, 0, sizeof(pz));
	memset(min_dist, 0, sizeof(min_dist));
	memset(trust, 0, sizeof(trust));
	average_distance = 0;

	memset(&best, 0, sizeof(best));
	memset(&candidate, 0, sizeof(candidate));
	best.radius = 1;
	candidate.radius = 1;

	active_health = START_HEALTH;
	candidate_health = 0;
	health_alpha = 2.0f / (HEALTH_WINDOW_S * rate_hz + 1.0f);
	sample_divider = (int)(rate_hz / SAMPLE_RATE_HZ + 0.5f);
	if (sample_divider < 1)
		sample_divider = 1;
	sample_counter = 0;
	movement_threshold = HEALTH_MOVEMENT_THRESHOLD * (100.0f / rate_hz) * (100.0f / rate_hz);
	stall_counter = 0;
	stall_limit = (int)(STALL_RESTART_S * rate_hz);
	revision = 0;

	memset(last_sample, 0, sizeof(last_sample));
	start_time = now_ms;
	healthy_since = now_ms;
	hardened_time = 0;
	last_solve_time = now_ms - SOLVER_THROTTLE_MS;
	last_log_time = now_ms;
	improvements = 0;
	force_replace_count = 0;
	collecting = false;
	is_healthy = false;
	hardened = false;
	hardening_complete = false;
	force_replacing = false;
	fusion_ready = false;
}

void magcal_set_calibration(const float bias[3], float radius)
{
	memset(&best, 0, sizeof(best));
	best.radius = 1;
	if (radius > 0 && isfinite(radius) && isfinite(bias[0]) && isfinite(bias[1]) && isfinite(bias[2]))
	{
		memcpy(best.bias, bias, sizeof(best.bias));
		best.radius = radius;
	}
}

bool magcal_get_calibration(struct magcal_calibration *cal)
{
	*cal = best;
	return has_calibration(&best);
}

uint32_t magcal_get_revision(void)
{
	return revision;
}

void magcal_process(float m[3], int64_t now_ms, bool mag_disturbed)
{
	if (m[0] == 0 && m[1] == 0 && m[2] == 0)
		return;
	tick(now_ms);
	provide_sample(m, now_ms, mag_disturbed);

	float movement = dist_sq(m[0], m[1], m[2], last_sample[0], last_sample[1], last_sample[2]);
	memcpy(last_sample, m, sizeof(last_sample));

	// health only changes with movement, sitting still does not prove anything
	if (movement > movement_threshold)
	{
		health_add(&active_health, score_sample(m, &best));
		health_add(&candidate_health, score_sample(m, &candidate));

		if (hardened && active_health < HEALTHY_THRESHOLD && candidate_health < CANDIDATE_MIN_PROMOTION_HEALTH)
		{
			if (++stall_counter > stall_limit)
				restart_collection(now_ms);
		}
		else
		{
			stall_counter = 0;
		}
	}

	if (has_calibration(&best))
		for (int i = 0; i < 3; i++)
			m[i] -= best.bias[i];
}

bool magcal_is_healthy(void)
{
	return is_healthy;
}

bool magcal_fusion_ready(void)
{
	return fusion_ready;
}

void magcal_get_status(struct magcal_status *status)
{
	status->has_calibration = has_calibration(&best);
	status->healthy = is_healthy;
	status->hardened = hardened;
	status->collecting = collecting;
	status->active_health = active_health;
	status->candidate_health = candidate_health;
	status->points = count_points();
	status->improvements = improvements;
	status->best = best;
	status->candidate = candidate;
}
