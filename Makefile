CXX      := g++
CXXFLAGS := -O3 -std=c++20 -Wall -Wextra -Wpedantic -march=native -Isrc
LDFLAGS  := -llapack -lblas -lm

BUILD_DIR    := build
TEST_BIN     := $(BUILD_DIR)/test_theorems
EXT_TEST_BIN := $(BUILD_DIR)/test_extensions
SIM_BIN      := $(BUILD_DIR)/hilbert_sim
SPACE_BIN    := $(BUILD_DIR)/spacetime_sim
DARWIN_BIN   := $(BUILD_DIR)/darwinism_sim
TWOBODY_BIN  := $(BUILD_DIR)/twobody_gravity_sim
PW_BIN       := $(BUILD_DIR)/page_wootters_sim

.PHONY: all test test_extensions sim spacetime darwinism twobody page_wootters viz viz_darwinism viz_twobody viz_page_wootters viz_extensions analyze pipeline clean

all: $(TEST_BIN) $(EXT_TEST_BIN) $(SIM_BIN) $(SPACE_BIN) $(DARWIN_BIN) $(TWOBODY_BIN) $(PW_BIN)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(TEST_BIN): tests/test_theorems.cpp src/pauli_transform.hpp src/mereology_engine.hpp src/emergent_geometry.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) tests/test_theorems.cpp -o $(TEST_BIN) $(LDFLAGS)

$(EXT_TEST_BIN): tests/test_extensions.cpp src/pauli_transform.hpp src/mereology_engine.hpp src/emergent_geometry.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) tests/test_extensions.cpp -o $(EXT_TEST_BIN) $(LDFLAGS)

$(SIM_BIN): src/main.cpp src/pauli_transform.hpp src/mereology_engine.hpp src/emergent_geometry.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) src/main.cpp -o $(SIM_BIN) $(LDFLAGS)

$(SPACE_BIN): src/spacetime_sim.cpp src/spacetime_ether.hpp src/emergent_geometry.hpp src/mereology_engine.hpp src/pauli_transform.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) src/spacetime_sim.cpp -o $(SPACE_BIN) $(LDFLAGS)

$(DARWIN_BIN): src/quantum_darwinism_sim.cpp src/spacetime_ether.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) src/quantum_darwinism_sim.cpp -o $(DARWIN_BIN) $(LDFLAGS)

$(TWOBODY_BIN): src/twobody_gravity_sim.cpp src/spacetime_ether.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) src/twobody_gravity_sim.cpp -o $(TWOBODY_BIN) $(LDFLAGS)

$(PW_BIN): src/page_wootters_sim.cpp src/spacetime_ether.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) src/page_wootters_sim.cpp -o $(PW_BIN) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

test_extensions: $(EXT_TEST_BIN)
	./$(EXT_TEST_BIN)

sim: $(SIM_BIN)
	./$(SIM_BIN)

spacetime: $(SPACE_BIN)
	./$(SPACE_BIN)

darwinism: $(DARWIN_BIN)
	./$(DARWIN_BIN)

twobody: $(TWOBODY_BIN)
	./$(TWOBODY_BIN)

page_wootters: $(PW_BIN)
	./$(PW_BIN)

viz_darwinism:
	python3 scripts/viz_darwinism.py

viz_twobody:
	python3 scripts/viz_twobody_gravity.py

viz_page_wootters:
	python3 scripts/viz_page_wootters.py

viz_extensions: viz_darwinism viz_twobody viz_page_wootters

viz: viz_extensions
	python3 scripts/visualize_spacetime.py

analyze:
	python3 scripts/analyze_results.py --update-docs --compact

pipeline:
	./scripts/run_pipeline.sh

clean:
	rm -rf $(BUILD_DIR)
