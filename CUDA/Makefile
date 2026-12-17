NVCC=nvcc
FLAGS=-std=c++17 -O3 -Iinclude

HEADERS=grid.hpp wavelets.hpp solver.cuh
SRCS=main.cpp solver.cu
TARGET=elastic_modeling

all:$(TARGET)

$(TARGET):$(SRCS) $(HEADERS)
	$(NVCC) $(FLAGS) $(SRCS) $(HEADERS) -o $(TARGET)

clean:
	rm -f $(TARGET)

modeling:
	./elastic_modeling
