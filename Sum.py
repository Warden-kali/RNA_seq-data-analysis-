#The folloeing are the code which are used in the final program, and all the code had been coolected and summarized
    '''
    软件包	版本号
    python	3.11
    scanpy	1.10.4
    anndata	0.11.3
    umap	0.5.7
    numpy	2.1.0
    scipy	1.15.1
    pandas	2.2.3
    scikit-learn	1.6.1
    statsmodels	0.14.4
    igraph	0.11.8
    pynndescent	0.5.13
    mygene	1.42.0
    omicverse	1.6.10
    decoupleR	2.9.7
    sctour	1.0.0
    scib	1.4.7
    matplotlab	3.10.3
    seaborn	0.10.1

    '''
    #附录1 单批数据预处理与初步分析的python代码
    import scanpy as sc
    import os
    import math 
    import itertools
    import numpy as np
    import pandas as pd
    import matplotlib
    import matplotlib.pyplot as plt
    import glob
    import warnings

    #进行颜色，字体，作图的设置
    results_file = '/data/… .h5ad'  #处理后结果储存位置
    plt.ion()
    plt.rcParams['savefig.format']='svg'
    warnings.filterwarnings("ignore")
    #plt.rc('font',family='Times New Roman')
    my_colors=["#1EB2A6","#ffc4a3","#e2979c","#F67575"]
    sc.settings.verbosity = 3
    sc.logging.print_header()
    sc.settings.set_figure_params(dpi=80, facecolor='white')

    #读取文件
    list1=glob.glob("/data/ruoqing/DATA/GSE87038/*.txt")
    adata_list = []
    for file in list1:
        try:
            df = sc.read_text(file, delimiter="\t")
            adata = sc.AnnData(df.T)
            adata.obs["sample"] = os.path.basename(file)
            adata_list.append(adata)
        except Exception as e:
            print(f" {file} 读取失败: {e}")
    
    #查看数据
    print(adata_all)
    print(adata_all.to_df().head())  # 查看前几行的基因表达数据
    print(f"total cells: {adata_all.obs.shape[0]}")
    print(adata_all.obs["sample"].value_counts())

    #转换Gene ID
    import pandas as pd
    import mygene
        print(f"Before replacement, genes: {adata_all.n_vars}")
    # 初始化 MyGeneInfo
    mg = mygene.MyGeneInfo()
    # 获取 Ensembl IDs
    ensembl_ids = adata_all.var_names.tolist()
    # 查询基因符号，提取基因符号，并处理 None 值
    query_result = mg.querymany(ensembl_ids, scopes='ensembl.gene', fields='symbol', species='mouse')
    gene_symbols = [res.get('symbol', 'Unknown') for res in query_result]
    # 解决长度不匹配问题
    if len(gene_symbols) > len(adata_all.var.index):
        gene_symbols = gene_symbols[:len(adata_all.var.index)]
    elif len(gene_symbols) < len(adata_all.var.index):
        gene_symbols.extend(['Unknown'] * (len(adata_all.var.index) - len(gene_symbols)))
    # 将查到的基因符号替换 Ensembl ID，没查到的保留 Ensembl ID
    id_to_symbol = {res['query']: res.get('symbol', None) for res in query_result}
    gene_symbols = [id_to_symbol.get(ens_id, ens_id) for ens_id in ensembl_ids]
    adata_all.var_names = gene_symbols
    print(adata_all.var_names[:10])
    print(f"After replacement, number of genes: {len(adata_all.var_names)}")

    #筛选表达过少的基因和不合格的细胞
    sc.pl.highest_expr_genes(adata_all, n_top=20)
    sc.pp.filter_cells(adata_all, min_genes=200)
    sc.pp.filter_genes(adata_all, min_cells=5)

    #去除线粒体基因并可视化
    adata_all.var['mt'] = adata_all.var_names.str.startswith('mt- ')
    adata_all.var['mt'].head()
    sc.pp.calculate_qc_metrics(adata_all, qc_vars=['mt'],percent_top=None, log1p=False, inplace=True)
    sc.pl.violin(adata_all,['n_genes_by_counts'],jitter=0.4)
    sc.pl.violin(adata_all,['total_counts'],jitter=0.4)
    sc.pl.violin(adata_all,['pct_counts_mt'],jitter=0.4)

    ##保留线粒体基因数小于5的和总基因数大于1000,小于20000的细胞,以排除测序时双细胞,RNA污染
    #adata = adata_all[adata_all.obs.pct_counts_mt < 5, :]
        adata_all = adata_all[adata_all.obs.n_genes_by_counts < 10000, :]
        sc.pp.filter_cells(adata_all, min_genes=1000)  # 过滤基因数小于 1000 的细胞
        #sc.pp.filter_cells(adata_all, max_genes=10000)  # 过滤基因数大于10000的细胞
    #将细胞基因表达总数归一化并取对数以减少数据的离散化
    sc.pp.normalize_total(adata_all,target_sum=1e6)
    sc.pp.log1p(adata_all)
    #寻找高度变化基因
    sc.pp.highly_variable_genes(adata_all,min_mean=0.0125,max_mean=3,min_disp=0.5)
    sc.pl.highly_variable_genes(adata_all)

    #只保留HVGs
    adata_all = adata_all[:,adata_all.var.highly_variable]
    sc.pp.regress_out(adata_all,['total_counts','pct_counts_mt'])
    sc.pp.scale(adata_all,max_value=10)

    #PCA降维
    sc.tl.pca(adata_all, n_comps=60,svd_solver='arpack')
    sc.pl.pca(adata_all, color='samples', size=5)
    sc.pl.pca_variance_ratio(adata_all, log=True)
    #计算K邻接矩阵并进行UMAP和tSNE降维
    sc.pp.neighbors(adata_all, n_neighbors=10, n_pcs=60)
    sc.tl.umap(adata_all)
    sc.pl.umap(adata_all, color='samples', size=5)
    adata_all.write(results_file)
    sc.tl.tsne(adata_all)
    sc.pl.tsne(adata_all, color='samples', size=5)

    #Leiden聚类，寻找差异基因
    sc.tl.leiden(adata_all)
    adata.write(results_file)
    sc.tl.rank_genes_groups(adata_all,'leiden',method='wilcoxon')
    sc.pl.rank_genes_groups(adata_all,n_genes=25,sharey=False )
    adata_all.write(results_file)




    #附录2 数据整合与批次效应矫正的python代码
    import omicverse as ov
    import scanpy as sc 
    #import scvi
    #import scib
    import seaborn as sns
    import numpy as np
    import array

    #分别读取单批数据
    adata1=sc.read('/data/… .h5ad')
    adata1.obs['batch']='s1'
    print(adata1)

    adata2=sc.read('/data/ruoqing/Code/Python/GSE169210/GSE169210_raw.h5ad')
    adata2.obs['batch']='s2'
    print(adata2)
    …

    #合并数据并存储
    adatas = [ adata1, adata2, …]
    combined_adata = adatas[0].concatenate(
        *adatas[1:],
        join="inner",          
        batch_key="batch"
    )
    adata_all=combined_adata
    adata_all.write_h5ad("/data/ruoqing/Code/combat/combat_raw.h5ad", compression = 'gzip')

    #去除空值，确保基因名唯一
    adata_all.X = np.nan_to_num(adata_all.X, nan=0)
    adata_all.var_names = adata_all.var_names.astype(str)
    adata_all.var = adata_all.var.astype(str)
    # 检查并删除重复基因名
    adata = adata_all[:, ~adata_all.var_names.duplicated()]
    ov.utils.store_layers(adata,layers='counts')

    #归一化
    adata=ov.pp.preprocess(adata,mode='shiftlog|pearson')
    adata
    adata.write_h5ad("/data/ruoqing/Code/combat/combat_test.h5ad", compression = 'gzip')

    #提取并保留HVGs
    sc.pp.highly_variable_genes(adata_all,min_mean=0.0125,max_mean=3,min_disp=0.5)
    sc.pl.highly_variable_genes(adata_all)

    #PCA降维
    sc.tl.pca(adata_all, n_comps=60,svd_solver='arpack')
    sc.pl.pca(adata_all, color='total_counts', size=5)
    sc.pl.pca_variance_ratio(adata_all, log=True)
    results_file = '/data/ruoqing/Code/combat/combat_HVGs.h5ad'
    adata_all.write(results_file)

    #计算K邻接矩阵并进行Leiden聚类
    sc.pp.neighbors(adata, n_neighbors=15,
                    n_pcs=30,use_rep='X_pca')
    sc.tl.leiden(adata, key_added="leiden_res1", resolution=0.2)
    adata.obsm["X_mde"] = ov.utils.mde(adata.obsm["X_pca"])

    #获取聚类的基因表达点状热图
    sc.tl.rank_genes_groups(
        adata, groupby="leiden_res1", use_raw=False,
        method="wilcoxon", key_added="dea_leiden_aucs_res1"
    )
    sc.pl.rank_genes_groups_dotplot(adata,groupby='leiden_res1',
                                    cmap='RdBu_r',key='dea_leiden_aucs_res1',
                                    standard_scale='var',n_genes=3)

    #UMAP降维并对批次与聚类结果可视化
    sc.tl.umap(adata)
    sc.pl.umap(adata, color=['batch','leiden_res1'],size = 1)
    print(adata.to_df().head())

    #harmony整合去批次
    adata_H = adata
    adata_harmony=ov.single.batch_correction(adata_H,batch_key='batch',
                                            methods='harmony',n_pcs=50)
    adata_H.obsm["X_mde_harmony"] = ov.utils.mde(adata_H.obsm["X_harmony"])
    ov.utils.embedding(adata_H,
                    basis='X_mde_harmony',frameon='small',
                    color=['batch','leiden_res1'],show=False)
    harmony_file = '/data/ruoqing/Code/combat/harmony_HVGs.h5ad'
    adata_H.write(harmony_file)

    #scanorama整合去批次
    adata_scanorama=ov.single.batch_correction(adata,batch_key='batch',methods='scanorama',n_pcs=50)
    adata.obsm["X_mde_scanorama"] = ov.utils.mde(adata.obsm["X_scanorama"])
    ov.utils.embedding(adata,
                    basis='X_mde_scanorama',frameon='small',
                    color=['batch','leiden_res1'],show=False)

    #combat整合去批次
    adata_combat=ov.single.batch_correction(adata,batch_key='batch',
                                            methods='combat',n_pcs=50)
    adata
    adata.obsm["X_mde_combat"] = ov.utils.mde(adata.obsm["X_combat"])
    ov.utils.embedding(adata,
                    basis='X_mde_combat',frameon='small',
                    color=['batch','leiden_res1'],show=False)
    #运用scib对数据批次效应矫正效果进行评估
    from scib_metrics.benchmark import Benchmarker
    bm = Benchmarker(
        adata,
        batch_key="batch",
        label_key="cell_type",
        embedding_obsm_keys=["X_pca", "X_combat", "X_harmony”, “X_scanorama”,],
        n_jobs=8,
    )
    bm.benchmark()

    #附录3 细胞注释
    import scanpy as sc
    import decoupler as dc
    import numpy as np

    adata = sc.read("/data/… .h5ad")   #读取数据（整合后的）
    adata.X = np.nan_to_num(adata.X, nan=0)

    #PCA降维
    sc.tl.pca(adata, svd_solver='arpack')
    dc.swap_layer(adata, 'log_norm', X_layer_key=None, inplace=True)
    # 计算KNN图
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    # UMAP降维
    sc.tl.umap(adata)
    # Leiden聚类
    sc.tl.leiden(adata, flavor='igraph', n_iterations=2, directed=False, resolution=0.2)

    # 可视化
    sc.pl.umap(adata, color='leiden', title='RNA UMAP',
            frameon=False, legend_fontweight='normal', legend_fontsize=15)
    # 通过Omnipath连接PanglaoDB
    markers = dc.get_resource(
        name='PanglaoDB',
        organism='mouse',
        license='academic'
    )
    markers
    #基于Leiden聚类对细胞进行注释
    df = dc.rank_sources_groups(adata, groupby='leiden', reference='rest', method='t-test_overestim_var')
    n_ctypes = 3
    ctypes_dict = df.groupby('group').head(n_ctypes).groupby('group')['names'].apply(lambda x: list(x)).to_dict()
    ctypes_dict
    #做出基因表达热图
    sc.pl.matrixplot(adata, ctypes_dict, 'leiden', dendrogram=True, standard_scale='var',
                    colorbar_title='Z-scaled scores', cmap='RdBu_r')
    annotation_dict = df.groupby('group').head(1).set_index('group')['names'].to_dict()

    #将注释后的细胞类型保存并进行可视化
    adata.obs['cell_type'] = [annotation_dict[clust] for clust in adata.obs['leiden']]

    附录4 细胞轨迹建模的python代码
    #基于sctour的细胞轨迹建模
    import sctour as sct
    import scanpy as sc
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

    #读取整合后的数据
    adata = sc.read('/data/… .h5ad')

    #提取HVGs
    sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
    sc.pp.highly_variable_genes(adata,min_mean=0.0125,max_mean=3,min_disp=0.5)
    adata = adata[:, adata.var.highly_variable]

    # 逆向归一化
    adata.X = np.expm1(adata.X)
    normalization_factors = np.sum(adata.X, axis=1) / 1e6   # 计算归一化因子
    adata.X = adata.X * normalization_factors[:, np.newaxis]

    #运用sctour进行训练
    adata.X = np.floor(adata.X).astype(int)
    tnode=sct.train.Trainer(adata,loss_mode='nb',alpha_recon_lec=0.5,alpha_recon_lode=0.5)
    tnode.train()

    #存储时序信息，计算K邻接矩阵，UMAP降维并对训练结果进行可视化
    adata.obs['ptime'] = tnode.get_time()
    mix_zs, zs, pred_zs = tnode.get_latentsp(alpha_z=0.5, alpha_predz=0.5)
    adata.obsm['X_TNODE'] = mix_zs
    adata.obsm['X_VF']=tnode.get_vector_field(adata.obs['ptime'].values,adata.obsm['X_TNODE'])
    adata = adata[np.argsort(adata.obs['ptime'].values), :]
    sc.pp.neighbors(adata, use_rep='X_TNODE', n_neighbors=15)
    sc.tl.umap(adata, min_dist=0.1)
    sc.pl.umap(adata, color=['n_genes','sample', 'batch'], legend_loc='on data')
        




    #基于staVIA的细胞轨迹建模
    import scanpy as sc
    import omicverse as ov
    from omicverse.externel import VIA
    import matplotlib.pyplot as plt

    #保留前2000个HVGs并进行PCA降维
    adata=ov.pp.preprocess(adata,mode='shiftlog|pearson',n_HVGs=2000,)
    adata.raw = adata
    adata = adata[:, adata.var.highly_variable_features]
    ov.pp.scale(adata)
    ov.pp.pca(adata,layer='scaled',n_pcs=50)

    #进行UMAP降维
    ov.pp.neighbors(adata,use_rep='scaled|original|X_pca',n_neighbors=15,n_pcs=30)
    ov.pp.umap(adata,min_dist=1)

    #设定训练参数并训练
    ncomps=30
    knn=15
    v0_random_seed=4
    root_user = ‘’
    memory = 10
    dataset = ''
    use_rep = 'scaled|original|X_pca'
    clusters = 'clusters'
    basis='X_umap'
    v0 = VIA.core.VIA(data=adata.obsm[use_rep][:, 0:ncomps], 
                true_label=adata.obs[clusters], 
                edgepruning_clustering_resolution=0.15, cluster_graph_pruning=0.15,
                knn=knn,  root_user=root_user, resolution_parameter=1.5,
                dataset=dataset, random_seed=v0_random_seed, memory=memory)#, do_compute_embedding=True, embedding_type='via-atlas')
    v0.run_VIA()

    #对结果进行可视化并做出矢量图
    adata.obs['pt_via']=v0.single_cell_pt_markov
    ov.pl.embedding(adata,basis='X_umap',
                    color=['pt_via'],
                    frameon='small',cmap='Reds')
    fig, ax = VIA.core.via_streamplot_ov(adata,'clusters',
                                v0, embedding=adata.obsm['X_umap'], dpi=80,
                                density_grid=0.8, scatter_size=30, 
                                scatter_alpha=0.3, linewidth=0.5)
    fig.set_size_inches(5,5)
    fig, ax = VIA.core.via_streamplot_ov(adata,'clusters',
                            v0,density_grid=0.8,scatter_size=30,
    color_scheme='time',linewidth=0.5, min_mass=1,cutoff_perc=5,scatter_alpha=0.3, marker_edgewidth=0.1, 
    density_stream=2,smooth_transition=1,smooth_grid=0.5,dpi=80,)
    fig.set_size_inches(5,5)
        
    #基于PAGA的细胞轨迹模型构建
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import seaborn as sns 

    #进行PCA、UMAP降维，并运用leiden聚类分析
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.umap(adata)
    sc.tl.leiden(adata)



    #运行PAGA，并进行可视化
    sc.tl.paga(adata, groups='cell_type')
    sc.pl.paga(adata, threshold=0.03, show=False)
    sc.pl.paga(adata, color=['leiden', ‘cell_type’])
