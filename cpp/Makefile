CXX ?= c++
CPPFLAGS += $(shell pkg-config --cflags htslib 2>/dev/null)
CXXFLAGS ?= -O3 -DNDEBUG -std=c++17 -pthread -Wall -Wextra -Wpedantic
LDLIBS += $(shell pkg-config --libs htslib 2>/dev/null)

ifeq ($(strip $(LDLIBS)),)
LDLIBS = -lhts
endif

ifneq ($(CONDA_PREFIX),)
CPPFLAGS += -I$(CONDA_PREFIX)/include
LDFLAGS += -L$(CONDA_PREFIX)/lib -Wl,-rpath,$(CONDA_PREFIX)/lib
endif

.PHONY: all clean

all: kmer_pipeline

kmer_pipeline: kmer_pipeline.cpp locus_counts.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@

clean:
	$(RM) kmer_pipeline
