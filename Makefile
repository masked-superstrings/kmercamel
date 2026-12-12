.PHONY: all clean test cpptest bmstest converttest verify quick-verify

CXX=         g++
CXXFLAGS=    -g -Wall -Wno-unused-function -std=c++17 -O2 -I/opt/homebrew/include
LDFLAGS=     -lz -lglpk -L/opt/homebrew/lib
LARGEFLAGS=  -DLARGE_KMERS
ELARGEFLAGS=  -DEXTRA_LARGE_KMERS
SRC=         src
TESTS=       tests
GTEST=       $(TESTS)/googletest/googletest
DATA=        data
SOURCES=     $(wildcard $(SRC)/*.cpp $(SRC)/*.h $(SRC)/*/*.h $(SRC)/*/*.include $(SRC)/*/*.build)
TESTSOURCES= $(wildcard $(TESTS)/*.cpp $(TESTS)/*.h)


all: kmercamel

test: cpptest bmstest verify

# Besides the tests of the command line, check on simplitigs for several k that the BMS archives contain a greedy
# superstring of the input (by a checker which is independent of the implementation of the greedy algorithm),
# and that bms2unitigs decodes the input simplitigs from the archives computed with -u (which keep their orientation).
bmstest: kmercamel bms_verify
	python3 $(TESTS)/bms_test.py
	mkdir -p bin
	for k in 13 31 63 127; do \
		./kmercamel ms2spss -k $$k -o bin/spss-k$$k.fa $(DATA)/global-k$${k}c.fa 2> /dev/null && \
		./kmercamel bms -k $$k -o bin/bms-k$$k bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k bin/spss-k$$k.fa bin/bms-k$$k && \
		./kmercamel bms -k $$k -u -o bin/bms-k$${k}u bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k -u bin/spss-k$$k.fa bin/bms-k$${k}u && \
		./kmercamel bms2unitigs -k $$k bin/bms-k$${k}u 2> /dev/null && \
		grep -v '^>' bin/spss-k$$k.fa | LC_ALL=C sort > bin/spss-k$$k.sorted && \
		grep -v '^>' bin/bms-k$${k}u.unitigs.fa | LC_ALL=C sort | cmp - bin/spss-k$$k.sorted && \
		echo "bms2unitigs: the decoded unitigs are the input ones for k=$$k" || exit 1; \
	done

bms_verify: $(TESTS)/bms_verify.cpp $(TESTS)/greedy_verifier.h $(SRC)/kseq.h
	$(CXX) $(CXXFLAGS) $(TESTS)/bms_verify.cpp -o $@ -lz

mask-verify:
	./verify.py --k 13 --superstring_path $(DATA)/global-k13c.fa $(DATA)/spneumoniae.fa
	./verify.py --k 31 --superstring_path $(DATA)/global-k31c.fa $(DATA)/spneumoniae.fa
	./verify.py --k 63 --superstring_path $(DATA)/global-k63c.fa $(DATA)/spneumoniae.fa
	./verify.py --k 127 --superstring_path $(DATA)/global-k127c.fa $(DATA)/spneumoniae.fa


verify: verify.py kmercamel
	./verify.py --simplitigs --k 31 $(DATA)/simplitigs-k31.fa
	./verify.py $(DATA)/spneumoniae.fa

quick-verify: verify.py kmercamel
	./verify.py --simplitigs --k 31 $(DATA)/simplitigs-k31.fa
	./verify.py --quick $(DATA)/spneumoniae.fa

cpptest: kmercameltest kmercameltest-large kmercameltest-extra-large
	./kmercameltest
	./kmercameltest-large
	./kmercameltest-extra-large

kmercamel: $(SRC)/main.cpp $(SOURCES) src/version.h
	./create-version.sh
	$(CXX) $(CXXFLAGS) $(SRC)/main.cpp -o $@ $(LDFLAGS)
	cp kmercamel  🐫 || true

kmercameltest: $(TESTS)/unittest.cpp gtest-all.o $(SOURCES) $(TESTSOURCES)
	$(CXX) $(CXXFLAGS) -isystem $(GTEST)/include -I $(GTEST)/include $(TESTS)/unittest.cpp gtest-all.o -pthread -o $@ $(LDFLAGS)

kmercameltest-large: $(TESTS)/unittest.cpp gtest-all.o $(SOURCES) $(TESTSOURCES)
	$(CXX) $(CXXFLAGS) -isystem $(GTEST)/include -I $(GTEST)/include $(TESTS)/unittest.cpp gtest-all.o -pthread -o $@ $(LDFLAGS) $(LARGEFLAGS)

kmercameltest-extra-large: $(TESTS)/unittest.cpp gtest-all.o $(SOURCES) $(TESTSOURCES)
	$(CXX) $(CXXFLAGS) -isystem $(GTEST)/include -I $(GTEST)/include $(TESTS)/unittest.cpp gtest-all.o -pthread -o $@ $(LDFLAGS) $(ELARGEFLAGS)

gtest-all.o: $(GTEST)/src/gtest-all.cc
	$(CXX) $(CXXFLAGS) -isystem $(GTEST)/include -I $(GTEST)/include -I $(GTEST) -DGTEST_CREATE_SHARED_LIBRARY=1 -c -pthread $(GTEST)/src/gtest-all.cc -o $@

src/version.h: src/version
	./create-version.sh


clean:
	rm -f kmercamel
	rm -f 🐫 || true
	rm -f kmercameltest
	rm -f kmercameltest-large
	rm -f kmercameltest-extra-large
	rm -f bms_verify
	rm -r -f ./bin
	rm -f gtest-all.o
	rm -f src/version.h
