.PHONY: all clean test cpptest bmstest kmertest converttest verify quick-verify

CXX=         g++
CXXFLAGS=    -g -Wall -Wno-unused-function -std=c++17 -O2 -pthread -I/opt/homebrew/include
LDFLAGS=     -lz -lglpk -pthread -L/opt/homebrew/lib
LARGEFLAGS=  -DLARGE_KMERS
ELARGEFLAGS=  -DEXTRA_LARGE_KMERS
SRC=         src
TESTS=       tests
GTEST=       $(TESTS)/googletest/googletest
DATA=        data
SOURCES=     $(wildcard $(SRC)/*.cpp $(SRC)/*.h $(SRC)/*/*.h $(SRC)/*/*.include $(SRC)/*/*.build)
TESTSOURCES= $(wildcard $(TESTS)/*.cpp $(TESTS)/*.h)


all: kmercamel

test: cpptest bmstest kmertest verify

# Besides the tests of the command line, check on simplitigs for several k that the BMS archives contain a greedy
# superstring of the input (by a checker which is independent of the implementation of the greedy algorithm),
# and that bms2unitigs decodes the input simplitigs from the archives computed with -u (which keep their orientation).
# The same is checked for the memory-efficient variant (-E), also for the masked superstrings computed by it.
bmstest: kmercamel bms_verify ms_verify
	python3 $(TESTS)/bms_test.py
	mkdir -p bin
	for k in 13 31 63 127; do \
		./kmercamel ms2spss -k $$k -o bin/spss-k$$k.fa $(DATA)/global-k$${k}c.fa 2> /dev/null && \
		./kmercamel bms -k $$k -o bin/bms-k$$k bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k bin/spss-k$$k.fa bin/bms-k$$k && \
		./kmercamel bms -k $$k -t 4 -o bin/bms-k$$k bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k bin/spss-k$$k.fa bin/bms-k$$k && \
		./kmercamel bms -k $$k -E -o bin/bms-k$${k}e bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k bin/spss-k$$k.fa bin/bms-k$${k}e && \
		./kmercamel bms -k $$k -E -u -o bin/bms-k$${k}eu bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k -u bin/spss-k$$k.fa bin/bms-k$${k}eu && \
		./kmercamel compute -k $$k -S -E -o bin/ms-k$${k}e.fa bin/spss-k$$k.fa 2> /dev/null && \
		./ms_verify -k $$k bin/spss-k$$k.fa bin/ms-k$${k}e.fa && \
		./kmercamel compute -k $$k -S -E -u -o bin/ms-k$${k}eu.fa bin/spss-k$$k.fa 2> /dev/null && \
		./ms_verify -k $$k -u bin/spss-k$$k.fa bin/ms-k$${k}eu.fa && \
		./kmercamel bms -k $$k -u -o bin/bms-k$${k}u bin/spss-k$$k.fa 2> /dev/null && \
		./bms_verify -k $$k -u bin/spss-k$$k.fa bin/bms-k$${k}u && \
		./kmercamel bms2unitigs -k $$k bin/bms-k$${k}u 2> /dev/null && \
		grep -v '^>' bin/spss-k$$k.fa | LC_ALL=C sort > bin/spss-k$$k.sorted && \
		grep -v '^>' bin/bms-k$${k}u.unitigs.fa | LC_ALL=C sort | cmp - bin/spss-k$$k.sorted && \
		echo "bms2unitigs: the decoded unitigs are the input ones for k=$$k" || exit 1; \
	done

bms_verify: $(TESTS)/bms_verify.cpp $(TESTS)/greedy_verifier.h $(SRC)/kseq.h
	$(CXX) $(CXXFLAGS) $(TESTS)/bms_verify.cpp -o $@ -lz

# Check that the masked superstrings computed from k-mers (with one and with more threads, in both models, also with
# the filtering by frequency) represent exactly the k-mers of the input and are results of the greedy algorithm for
# these k-mers (by a checker which is independent of the implementation). The whole genome is used for two values of k
# and its part, extended so that some k-mers occur more times, for the others.
kmertest: kmercamel ms_verify
	mkdir -p bin
	head -c 200000 $(DATA)/spneumoniae.fa > bin/part.fa
	head -c 250000 $(DATA)/spneumoniae.fa | tail -c 150000 | grep -v '>' >> bin/part.fa
	for t in 1 4; do \
		for k in 13 31; do \
			./kmercamel compute -k $$k -t $$t -o bin/ms-k$$k.fa $(DATA)/spneumoniae.fa 2> /dev/null && \
			./ms_verify -k $$k $(DATA)/spneumoniae.fa bin/ms-k$$k.fa || exit 1; \
		done; \
		for k in 2 5 32 33 63 64 127; do \
			./kmercamel compute -k $$k -t $$t -o bin/ms-k$$k.fa bin/part.fa 2> /dev/null && \
			./ms_verify -k $$k bin/part.fa bin/ms-k$$k.fa && \
			./kmercamel compute -k $$k -t $$t -u -o bin/ms-k$${k}u.fa bin/part.fa 2> /dev/null && \
			./ms_verify -k $$k -u bin/part.fa bin/ms-k$${k}u.fa && \
			./kmercamel compute -k $$k -t $$t -z 2 -o bin/ms-k$${k}z.fa bin/part.fa 2> /dev/null && \
			./ms_verify -k $$k -z 2 bin/part.fa bin/ms-k$${k}z.fa || exit 1; \
		done; \
	done

ms_verify: $(TESTS)/ms_verify.cpp $(TESTS)/greedy_verifier.h $(SRC)/kseq.h
	$(CXX) $(CXXFLAGS) $(TESTS)/ms_verify.cpp -o $@ -lz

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
	rm -f ms_verify
	rm -r -f ./bin
	rm -f gtest-all.o
	rm -f src/version.h
