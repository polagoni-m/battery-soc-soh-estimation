# Portable C99 build of the EKF, BMS logic, coupled cell model and limiter plus replay tools (gcc, no dynamic memory).
CC ?= gcc
CFLAGS ?= -std=c99 -O2 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off -Iinclude
BUILD ?= build

all: $(BUILD)/ekf_replay $(BUILD)/bms_replay $(BUILD)/test_c_units $(BUILD)/thermal_replay $(BUILD)/test_thermal_units

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/ekf_replay: tools/ekf_replay.c src/batt_ekf.c include/batt_ekf.h include/cell_tables.h | $(BUILD)
	$(CC) $(CFLAGS) -o $@ tools/ekf_replay.c src/batt_ekf.c -lm

$(BUILD)/bms_replay: tools/bms_replay.c src/bms.c include/bms.h | $(BUILD)
	$(CC) $(CFLAGS) -o $@ tools/bms_replay.c src/bms.c

$(BUILD)/test_c_units: tests/test_c_units.c src/batt_ekf.c src/bms.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ tests/test_c_units.c src/batt_ekf.c src/bms.c -lm

THERMAL = src/batt_thermal.c src/batt_limits.c src/batt_ekf.c
THERMAL_H = include/batt_thermal.h include/batt_limits.h include/batt_ekf.h include/cell_tables.h include/thermal_params.h

$(BUILD)/thermal_replay: tools/thermal_replay.c $(THERMAL) $(THERMAL_H) | $(BUILD)
	$(CC) $(CFLAGS) -o $@ tools/thermal_replay.c $(THERMAL) -lm

$(BUILD)/test_thermal_units: tests/test_thermal_units.c $(THERMAL) $(THERMAL_H) | $(BUILD)
	$(CC) $(CFLAGS) -o $@ tests/test_thermal_units.c $(THERMAL) -lm

test: $(BUILD)/test_c_units $(BUILD)/test_thermal_units
	./$(BUILD)/test_c_units
	./$(BUILD)/test_thermal_units

clean:
	rm -rf $(BUILD)

.PHONY: all test clean
