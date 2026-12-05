/*
 * Host test for the runtime magnetometer calibration.
 * Build and run: make -C tests/magcal
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "../../src/sensor/magcal/magcal.h"

static int failures;
#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static float frand(void)
{
	return (float)rand() / (float)RAND_MAX * 2.0f - 1.0f;
}

struct sim {
	float bias[3];
	float radius;
	float noise;
	float az, el, daz, del;
};

// field vector of a sensor being rotated around smoothly
static void sim_sample(struct sim *s, float dt, float m[3])
{
	s->daz += frand() * 4.0f * dt;
	s->del += frand() * 4.0f * dt;
	s->daz = fminf(fmaxf(s->daz, -6.0f), 6.0f);
	s->del = fminf(fmaxf(s->del, -6.0f), 6.0f);
	s->az += s->daz * dt;
	s->el += s->del * dt;
	m[0] = s->bias[0] + s->radius * cosf(s->el) * cosf(s->az) + frand() * s->noise;
	m[1] = s->bias[1] + s->radius * cosf(s->el) * sinf(s->az) + frand() * s->noise;
	m[2] = s->bias[2] + s->radius * sinf(s->el) + frand() * s->noise;
}

static int64_t run(struct sim *s, float rate, int64_t now, float seconds, float out_err[1])
{
	float dt = 1.0f / rate;
	int steps = (int)(seconds * rate);
	float err = 0;
	for (int i = 0; i < steps; i++)
	{
		float m[3];
		sim_sample(s, dt, m);
		float raw[3] = {m[0], m[1], m[2]};
		magcal_process(m, now, false);
		struct magcal_calibration cal;
		if (magcal_get_calibration(&cal))
			err = fabsf(sqrtf(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) - s->radius);
		(void)raw;
		now += (int64_t)(1000.0f / rate);
	}
	if (out_err)
		*out_err = err;
	return now;
}

static void test_converge(float rate)
{
	printf("-- converge at %.0fHz\n", rate);
	struct sim s = {{22.0f, -35.0f, 12.0f}, 48.0f, 0.4f, 0, 0, 4, 2};
	int64_t now = 1000;
	magcal_init(rate, now);

	now = run(&s, rate, now, 100, NULL);
	struct magcal_status st;
	magcal_get_status(&st);
	CHECK(st.points == 0, "points collected during startup delay: %d", st.points);
	CHECK(!st.healthy, "healthy without calibration");

	now = run(&s, rate, now, 900, NULL);
	magcal_get_status(&st);
	printf("health %.3f cand %.3f points %d improvements %d best %.2f %.2f %.2f r %.2f\n", st.active_health, st.candidate_health, st.points, st.improvements, st.best.bias[0], st.best.bias[1], st.best.bias[2], st.best.radius);
	CHECK(st.has_calibration, "no calibration found");
	CHECK(st.healthy, "calibration not healthy");
	for (int i = 0; i < 3; i++)
		CHECK(fabsf(st.best.bias[i] - s.bias[i]) < 1.0f, "bias %d off: %.2f vs %.2f", i, st.best.bias[i], s.bias[i]);
	CHECK(fabsf(st.best.radius - s.radius) < 1.0f, "radius off: %.2f", st.best.radius);

	// hard iron changes (e.g. something magnetic attached), should become unhealthy then recover
	s.bias[0] += 25.0f;
	s.bias[2] -= 20.0f;
	now = run(&s, rate, now, 20, NULL);
	CHECK(!magcal_is_healthy(), "still healthy after hard iron change");
	now = run(&s, rate, now, 1800, NULL);
	magcal_get_status(&st);
	printf("health %.3f cand %.3f points %d improvements %d best %.2f %.2f %.2f r %.2f\n", st.active_health, st.candidate_health, st.points, st.improvements, st.best.bias[0], st.best.bias[1], st.best.bias[2], st.best.radius);
	CHECK(st.healthy, "did not recover after hard iron change");
	for (int i = 0; i < 3; i++)
		CHECK(fabsf(st.best.bias[i] - s.bias[i]) < 1.5f, "bias %d off after change: %.2f vs %.2f", i, st.best.bias[i], s.bias[i]);
}

static void test_stored(void)
{
	printf("-- stored calibration\n");
	struct sim s = {{-18.0f, 9.0f, 40.0f}, 52.0f, 0.4f, 0, 0, 4, 2};
	int64_t now = 5000;
	magcal_init(100, now);
	magcal_set_calibration(s.bias, s.radius);
	CHECK(!magcal_is_healthy(), "healthy immediately");
	float err;
	now = run(&s, 100, now, 30, &err);
	CHECK(magcal_is_healthy(), "stored calibration not healthy after 30s of movement");
	CHECK(err < 2.0f, "corrected sample norm off by %.2f", err);
	CHECK(magcal_get_revision() == 0, "stored calibration was replaced");

	// stationary sensor must not change health
	struct magcal_status a, b;
	magcal_get_status(&a);
	s.noise = 0.2f;
	for (int i = 0; i < 6000; i++, now += 10)
	{
		float m[3] = {s.bias[0] + s.radius + frand() * s.noise, s.bias[1] + frand() * s.noise, s.bias[2] + frand() * s.noise};
		magcal_process(m, now, false);
	}
	magcal_get_status(&b);
	CHECK(fabsf(a.active_health - b.active_health) < 0.01f, "health changed while stationary");
}

static void test_wrong_stored(void)
{
	printf("-- wrong stored calibration\n");
	struct sim s = {{10.0f, 10.0f, -30.0f}, 45.0f, 0.4f, 0, 0, 4, 2};
	float wrong[3] = {-40.0f, 60.0f, 20.0f};
	int64_t now = 0;
	magcal_init(100, now);
	magcal_set_calibration(wrong, 45.0f);
	now = run(&s, 100, now, 60, NULL);
	CHECK(!magcal_is_healthy(), "wrong calibration is healthy");
	now = run(&s, 100, now, 900, NULL);
	struct magcal_status st;
	magcal_get_status(&st);
	CHECK(st.healthy, "wrong calibration was not replaced");
	for (int i = 0; i < 3; i++)
		CHECK(fabsf(st.best.bias[i] - s.bias[i]) < 1.0f, "bias %d off: %.2f vs %.2f", i, st.best.bias[i], s.bias[i]);
}

int main(void)
{
	srand(1);
	test_converge(100);
	test_converge(10);
	test_stored();
	test_wrong_stored();
	printf(failures ? "%d FAILED\n" : "OK\n", failures);
	return failures != 0;
}
