CC = g++

CFLAGS = -c -Wall --std=gnu++0x `pkg-config --cflags eigen3`
#LDFLAGS = -lisam -lamd -lcamd -lbtf -lcolamd -lccolamd -lcholmod -lcsparse -lcxsparse -lklu -lldl -lumfpack

all: ct.o diff.o ct.o

#robust_slam: robust_slam.o
#	$(CC) robust_slam.o $(LDFLAGS) -o robust_slam

ct.o: ct.cpp ct.hpp diff.hpp
	$(CC) $(CFLAGS) ct.cpp ct.hpp diff.hpp 

diff.o: diff.cpp diff.hpp
	$(CC) $(CFLAGS) diff.cpp

clean:
	rm -rf *.o robust_slam
