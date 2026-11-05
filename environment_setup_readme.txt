# Instructions
# Place gseapy-env.yml in project folder

# Open that location in terminal and run:
Conda env create -f gseapy-env.yml
# this will create the environment called gseapy-env

# activate the environment:
Conda activate gseapy-env

# test the environment:
python -c “import gseapy; print(‘GSEApy OK’)”
python -c “import pandas; print(‘Pandas OK’)”
python -c “import numpy; print(‘NumPy OK’)”
python -c “import scipy; print(‘SciPy OK’)”
python -c “import mygene; print(‘my gene OK’)”
python -c “import matplotlib; print(‘Matplotlib OK’)”
python -c “import streamlit; print(‘streamlit OK’)”
python -c “import pyvis; print(‘pyvis OK’)”
python -c “import plotly; print(‘plotly OK’)”
# should print OK for each environment



# alternatively, open the .yml file and look at the specific python version required
# create a new conda environment with that version of python
# DO NOT install pandas and numpy, this will install the latest versions
# instead, install gseapy first, the dependencies will install pandas and numpy in the exact versions needed to run gseapy.
# then install the other required libraries mentioned in yml file (pyvis, plotly, ,… etc)


# put the environment together by modifying the result of:
Conda env export -n gseapy-env > Desktop/env.yml
# this creates an exhaustive list which could take a while to setup, a lot of dependencies are implied already and using this list directly could take a while to implement exactly

# then used the following to get a list of packages installed by pip:
pip list --not-required
# pared down the requirements to include these and a couple other libraries

# if installed with conda instead of pip, could use --from-history argument in the env printing in conda
