# Star tracker in VHDL, with GHDL:
#   make -j4 test   all the tests
#   make synth      check that the design can be synthesized
#   make result     update the stars used by mainSTRHDL.m
GHDL    ?= ghdl
BUILD   := build
FLAGS   := --std=08 --workdir=$(BUILD)
RUN     := $(GHDL) -r $(FLAGS)
SEEDS   ?= 1 2 3

RTL := $(addprefix rtl/,starTrackerPkg.vhd seqDivider.vhd seqSqrt.vhd pixelWindow.vhd \
         starDetector.vhd starFifo.vhd starCentroider.vhd unitVector.vhd starTrackerTop.vhd \
         guideCatalogPkg.vhd starIdentifier.vhd starTrackerIdTop.vhd)
TB  := $(addprefix tb/,starTestPkg.vhd tbArithmetic.vhd tbStarTracker.vhd tbStarIdentifier.vhd tbStarField.vhd)

.PHONY: test unit field synth result clean

test: unit field
unit: run-tbArithmetic run-tbStarTracker run-tbStarIdentifier
# One full 2048x2048 image for each noise seed.
field: $(addprefix field-,$(SEEDS))

$(BUILD)/analyzed: $(RTL) $(TB)
	mkdir -p $(BUILD)
	$(GHDL) -a $(FLAGS) $(RTL) $(TB)
	touch $@

run-%: $(BUILD)/analyzed
	$(RUN) $* --assert-level=error

field-%: $(BUILD)/analyzed
	$(RUN) tbStarField -gSEED=$* --assert-level=error

# Check that the design can be synthesized. It needs no board or vendor tool.
synth: $(BUILD)/analyzed
	$(GHDL) --synth $(FLAGS) starTrackerIdTop > $(BUILD)/netlist.vhd

# Update the stars that mainSTRHDL.m uses.
result: $(BUILD)/analyzed
	$(RUN) tbStarField -gSEED=1 -gRESULT_FILE=tb/vectors/starFieldResult.txt --assert-level=error

clean:
	rm -rf $(BUILD)
