CPP=g++
PYTHON=python3

all: testcplusplusHeaderOnly

cplusplusHeaderOnly:
	$(CPP) -o OneEuroFilterCppHeaderOnly Test.cpp ; \
	./OneEuroFilterCppHeaderOnly > test.csv

testcplusplusHeaderOnly: cplusplusHeaderOnly
	$(PYTHON) ../test.py cppHeaderOnly test.csv
