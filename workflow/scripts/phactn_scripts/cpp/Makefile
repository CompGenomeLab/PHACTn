CXX = g++
CXXFLAGS = -O3 -std=c++17

all: computescores_FN computescores_NN computescores_FN_gapaware computescores_NN_gapaware

computescores_FN: phactn_score.cpp
	$(CXX) $(CXXFLAGS) -DNORM_FN=1 -o $@ $<

computescores_NN: phactn_score.cpp
	$(CXX) $(CXXFLAGS) -DNORM_FN=0 -o $@ $<

# gap-aware combined tool (folds postProba_indelPerc.py's merge step in);
# needs zlib to read IQ-TREE's *.state.gz files directly.
computescores_FN_gapaware: phactn_score_gapaware.cpp
	$(CXX) $(CXXFLAGS) -DNORM_FN=1 -o $@ $< -lz

computescores_NN_gapaware: phactn_score_gapaware.cpp
	$(CXX) $(CXXFLAGS) -DNORM_FN=0 -o $@ $< -lz

clean:
	rm -f computescores_FN computescores_NN computescores_FN_gapaware computescores_NN_gapaware

.PHONY: all clean
