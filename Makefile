CC = mpicc
CFLAGS = -O2 -Wall -Wextra -std=c11
LDLIBS = -lm
SRC = src/main.c src/dbscan.c src/partition.c src/border.c src/union_find.c src/utils.c
TARGET = parallel_dbscan

.PHONY: all clean run run1 data plot test-local

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) -o $(TARGET) $(SRC) $(LDLIBS)

data:
	python3 data/generate_data.py

run: $(TARGET)
	mpirun -np 3 --hostfile hostfile ./$(TARGET) data/dataset.csv 0.5 5

run1: $(TARGET)
	mpirun -np 1 ./$(TARGET) data/dataset.csv 0.5 5

plot:
	python3 visualize/plot_clusters.py output/output.csv

test-local:
	scripts/test_local.sh

clean:
	rm -f $(TARGET) output/output.csv output/clusters_3d.png
