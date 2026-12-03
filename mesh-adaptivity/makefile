
# ==========================================
# Mesh Adaptivity Project - Makefile
# ==========================================

.DEFAULT_GOAL := all

# MFEM configuration location
MFEM_CONFIG ?= $(HOME)/linux_mfem/mfem_ido/mfem/build/config/config.mk

# Import MFEM compiler and library settings
include $(MFEM_CONFIG)

# Name of the executable
TARGET = main

# Project source files (include those that exist)
SOURCES = $(wildcard main.cpp mesh_utils.cpp poisson.cpp monitor.cpp mmpde.cpp)

# Project header files
HEADERS = $(wildcard *.hpp)

# Build the program
all: $(TARGET)

$(TARGET): $(SOURCES) $(HEADERS) $(MFEM_CONFIG)
	$(MFEM_CXX) $(MFEM_FLAGS) $(SOURCES) -o $(TARGET) $(MFEM_LIBS)

# Run the program
run: $(TARGET)
	./$(TARGET)

# Remove compiled executable
clean:
	rm -f $(TARGET)

.PHONY: all run clean
