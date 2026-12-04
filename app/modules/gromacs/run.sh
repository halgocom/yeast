#! /bin/bash

read -p "Protocol name:": protocol
micromamba run -n openmm python /home/gromacs/app/scripts/$protocol.py