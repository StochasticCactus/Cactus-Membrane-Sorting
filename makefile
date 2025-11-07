# Compiler
FC = gfortran
# Flags
DEFINES = -DCART
INCLUDES = -I /usr/local/include/
LIBS_PATH = -L /usr/local/lib
LIBS = -lgmxfort
# Output
TARGET = rdf
# Source files
MAIN_SRC = rdf.f90
SRC = $(MAIN_SRC)

# Object files
OBJS = $(SRC:.f90=.o)

# Build rule
$(TARGET): $(OBJS)
	$(FC) $(DEFINES) $(LIBS_PATH) $(OBJS) $(INCLUDES) $(LIBS) -o $(TARGET)

# Rule to compile Fortran files to object files
%.o: %.f90
	$(FC) $(DEFINES) $(INCLUDES) -c $< -o $@

# Clean rule
clean:
	rm -f $(TARGET) $(OBJS) *.mod

.PHONY: clean
