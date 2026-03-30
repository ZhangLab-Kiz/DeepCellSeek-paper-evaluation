# 🧬 DeepCellSeek Evaluation Implementation

This repository shares the core implementation used in our paper for ontology-aware evaluation of cell type annotation.

Related link: If you want to use the DeepCellSeek toolkit, please visit [DeepCellSeek](https://github.com/ZhangLab-Kiz/DeepCellSeek/).

## 🔍 Code Organization

- R/
	Clean, modularized functions for mapping, hierarchy traversal, scoring, and cluster-level evaluation.
- reproducibility/
	Original workflow scripts kept for reproducibility.

## 📂 Script Overview

- ontology_mapping.R
	Build and update the cell type normalization mapping table.
- hierarchy_traversal.R
	Enrich mapped terms with Cell Ontology hierarchy paths.
- evaluate.R
	Run cluster-level evaluation and summarize model performance.

## ✅ Manual review

The auto-generated mapping table should be manually reviewed and corrected for ambiguous terms and mixed annotations.

## 📚 Citation

If you use DeepCellSeek in your research, please cite our work:
```
Xiao T, Hua D, Wang Y, et al. Benchmarking large language models for cell typing in single-cell RNA-Seq[J]. Briefings in Bioinformatics, 2025, 26(6): bbaf677,https://doi.org/10.1093/bib/bbaf677.
```

## 📝 License

This project is licensed under the MIT License - see the [LICENSE](https://github.com/ZhangLab-Kiz/DeepCellSeek-paper-evaluation/blob/main/LICENSE) file for details.

## 📬 Support and Contact

- **Primary Contact**: Dr. Chao Zhang (zhangchao@mail.kiz.ac.cn)
- **Developer Contact**: Tianxiang Xiao (xiaotianxiang251@mails.ucas.ac.cn)
- **Issues**: Please report bugs and feature requests via [GitHub Issues](https://github.com/ZhangLab-Kiz/DeepCellSeek-paper-evaluation/issues)