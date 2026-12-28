CXX      = g++
CXXFLAGS = -Wall -Wextra -std=c++17
SRC      = common/elp.cpp parser/parser.cpp physics/physics.cpp gnuplot/gnuplot.cpp lab/main.cpp

lab143: $(SRC)
	$(CXX) $(CXXFLAGS) $(SRC) -o lab143 -lm

run: lab143
	./lab143
