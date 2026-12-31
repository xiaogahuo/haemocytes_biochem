from sklearn.decomposition import PCA
from SUtils import *


def ThreeD_Plot_by_cluster(df, cols, name, group_col='final_cluster'):
    # 去掉缺失值，避免 PCA 报错
    df = df.dropna(subset=cols + [group_col]).copy()
    print(df.shape)

    X = df[cols].to_numpy(dtype=float)
    y = df[group_col].astype(int).to_numpy()
    eid = df['eid']

    pca = PCA(n_components=3)
    pca_result = pca.fit_transform(X)

    out_df = pd.DataFrame({
        'eid': eid,
        'final_cluster': y,
        'PC1': pca_result[:, 0],
        'PC2': pca_result[:, 1],
        'PC3': pca_result[:, 2],
    })
    out_path = result_path + f"{name}.xlsx"
    out_df.to_excel(out_path, index=False)

    # 删除 PC3 > 10 的点
    # 按绘图标签，PC3 对应 pca_result[:, 0]
    mask = pca_result[:, 0] <= 10
    pca_result = pca_result[mask]
    y = y[mask]
    print(f"删除 PC3 > 10 后剩余 {len(y)} 个点")

    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(111, projection='3d')

    # final_cluster = 1, 2
    colors = {1: '#1f77b4', 2: '#ff7f0e'}
    labels = {1: 'SMD', 2: 'ESD'}

    for g in sorted(set(y)):
        data = pca_result[y == g]
        ax.scatter(
            data[:, 0], data[:, 1], data[:, 2],
            c=colors.get(g, 'gray'),
            label=labels.get(g, f'Cluster {g}'),
            s=36
        )

    var = pca.explained_variance_ratio_ * 100
    ax.set_xlabel(f'PC1 ({var[0]:.1f}%)')
    ax.set_ylabel(f'PC2 ({var[1]:.1f}%)')
    ax.set_zlabel(f'PC3 ({var[2]:.1f}%)')
    ax.set_box_aspect([1, 1, 1])
    # ax.set_title('3D PCA of Hae_Bio by final_cluster')
    ax.legend(loc='upper right')

    plt.savefig(result_path + f"{name}.png", bbox_inches='tight')
    # plt.show()
    plt.clf()
    plt.close()


if __name__ == '__main__':
    subtype_num = 2
    df_Y = load_final_cluster('Hae_Bio_0.0', subtype_num)
    print(df_Y.shape)

    df_MDD = pd.read_csv(
        data_path + "Diag_MDD-0.0.csv",
        usecols=Hae_Bio + ['eid'],
        low_memory=False
    )
    print(df_MDD.shape)
    df_MDD = pd.merge(df_MDD, df_Y, on='eid', how='inner')
    print(df_MDD.shape)
    df_MDD = df_MDD[['eid', 'final_cluster'] + Hae_Bio]

    ThreeD_Plot_by_cluster(
        df_MDD,
        Hae_Bio,
        '3D_PCA_Hae_Bio_MDD_final_cluster'
    )
