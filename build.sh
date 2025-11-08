#!/bin/bash

sudo apt install gfortran -y

./install_lib.sh

make clean

make
