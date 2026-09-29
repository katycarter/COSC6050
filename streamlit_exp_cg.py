import streamlit as st
import pandas as pd
import numpy as np

# must run streamlit run streamlit_exp.py in terminal in VScode to run this
# use ctrl + C to stop
# ctrl + / to comment out highlighted code

st.write("Here's our first attempt at using data to create a table:")

st.write(pd.DataFrame({
    'first column': [1, 2, 3, 4],
    'second column': [10, 20, 30, 40]
}))

st.write("random df with some highlighting")
dataframe = pd.DataFrame(
    np.random.randn(10, 20),
    columns=('col %d' % i for i in range(20)))

st.dataframe(dataframe.style.highlight_max(axis=0))

st.write("line chart")
chart_data = pd.DataFrame(
     np.random.randn(20, 3),
     columns=['a', 'b', 'c'])

st.line_chart(chart_data)

# shut down with ctrl C

st.write(" ask user for input")
# create a df, ask user for input
df = pd.DataFrame({
    'first column': [1, 2, 3, 4],
    'second column': [10, 20, 30, 40]
    })
# option = st.selectbox(
#     'Which number do you like best?',
#      df['first column'])


# st.write(" have user select a col - display the values and select one to get the rowname")
# 'You selected: ', option

col = st.selectbox(
    'Which col?',
    df.columns
)
'You picked: ', col

#row = st.selectbox(
    #'Which row?'
   # df[])

