CXX      := g++
CXXFLAGS := -O3 -std=c++20 -fopenmp -march=native
SCI_INC  := /opt/cray/pe/libsci/default/GNU/12.3/x86_64/include
SCI_LIB  := /opt/cray/pe/libsci/default/GNU/12.3/x86_64/lib

cpafqmc_h14: src/cpafqmc_h14.cpp
	$(CXX) $(CXXFLAGS) -I$(SCI_INC) $< -o $@ -L$(SCI_LIB) -Wl,-rpath,$(SCI_LIB) -lsci_gnu_mp -lm

.PHONY: clean
clean:
	rm -f cpafqmc_h14
