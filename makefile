# Compiler
FC = gfortran

# Flags
FFLAGS = -O2 -g
DEFINES = -DCART
INCLUDES = -I/usr/local/include/
LIBS_PATH = -L/usr/local/lib
LIBS = -lgmxfort

# Output
TARGET = sort_membrane

# Source files
MAIN_SRC = sort_membrane.f90
SRC = $(MAIN_SRC)

# Object files
OBJS = $(SRC:.f90=.o)

# Build rule
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) $(DEFINES) $(LIBS_PATH) $(OBJS) $(LIBS) -o $(TARGET)

# Rule to compile Fortran files to object files
%.o: %.f90
	$(FC) $(FFLAGS) $(DEFINES) $(INCLUDES) -c $< -o $@

# Clean rule
clean:
	rm -f $(TARGET) $(OBJS) *.mod

# Install rule (optional)
install: $(TARGET)
	cp $(TARGET) /usr/local/bin/

.PHONY: clean install
