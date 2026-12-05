test: test_magcal
	./test_magcal

test_magcal: test_magcal.c ../../src/sensor/magcal/magcal.c ../../src/sensor/magcal/magcal.h
	$(CC) -O2 -Wall -Wextra -DMAGCAL_TEST_LOG -o $@ test_magcal.c ../../src/sensor/magcal/magcal.c -lm

clean:
	rm -f test_magcal

.PHONY: test clean
