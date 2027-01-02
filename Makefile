HAJIMU ?= ../../../jp/nihongo
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17
TARGET := hajimu_science.hjp
PYTHON ?= python3
ifeq ($(shell uname -s),Darwin)
BOOST_INCLUDE ?= /opt/homebrew/include
endif
ifneq ($(strip $(BOOST_INCLUDE)),)
CPPFLAGS += -isystem "$(BOOST_INCLUDE)"
endif
.PHONY: all test
all: $(TARGET)
$(TARGET): plugin.cpp $(wildcard *.hpp *.h) Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -I. -fPIC -shared $(LDFLAGS) plugin.cpp $(LDLIBS) -o $@
test: all
	$(PYTHON) tests/regression.py "$(HAJIMU)"
	$(PYTHON) tests/system_root.py "$(HAJIMU)"
	$(PYTHON) tests/budgeted.py "$(HAJIMU)"
