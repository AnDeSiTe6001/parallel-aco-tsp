CXX      = g++
CXXFLAGS = -O2 -std=c++17 -fopenmp -Wall -Wextra
TARGET   = aco_tsp

HEADERS  = tsplib.h aco_solver.h ant_system.h ant_colony_system.h mmas.h island_model.h

all: $(TARGET)

$(TARGET): main.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ main.cpp

clean:
	rm -f $(TARGET)

# ---------------------------------------------------------------
# Quick benchmark targets (requires TSPLIB .tsp files in ./data/)
# ---------------------------------------------------------------

INST     ?= data/berlin52.tsp
ISLANDS  ?= 4
ITER     ?= 500
ANTS     ?= 20

bench-as:
	./$(TARGET) $(INST) --algo AS   --islands $(ISLANDS) --iter $(ITER) --ants $(ANTS)

bench-acs:
	./$(TARGET) $(INST) --algo ACS  --islands $(ISLANDS) --iter $(ITER) --ants $(ANTS)

bench-mmas:
	./$(TARGET) $(INST) --algo MMAS --islands $(ISLANDS) --iter $(ITER) --ants $(ANTS)

bench-all:
	@echo "=== AS ===" && $(MAKE) -s bench-as
	@echo "=== ACS ===" && $(MAKE) -s bench-acs
	@echo "=== MMAS ===" && $(MAKE) -s bench-mmas
