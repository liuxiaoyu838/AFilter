import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split

# 读取CSV文件
df = pd.read_csv('2.csv')

# 手动打乱数据
df = df.sample(frac=1, random_state=42).reset_index(drop=True)

# 定义标签列
labels = df['output']

# 分割数据集
train_df, valid_df = train_test_split(df, test_size=0.2, stratify=labels, random_state=42)

def balance_classes(dataframe):
    """
    平衡数据框中各类别的比例为1:1
    """
    # 获取各类别的数量
    counts = dataframe['output'].value_counts()
    min_count = counts.min()
    # 下采样到最小类别的数量
    balanced_df = dataframe.groupby('output').apply(lambda x: x.sample(min_count)).reset_index(drop=True)
    return balanced_df

# 平衡验证集的标签比例
valid_df = balance_classes(valid_df)

# 保存到CSV文件
train_df.to_csv('vhvl_train_set.csv', index=False)
valid_df.to_csv('vhvl_valid_set.csv', index=False)

