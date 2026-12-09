"""Ancestry: where a genome sits among reference populations.

  panel.py   build the reference once (`genomemo ancestry build`): the sites used and the
             reference people typed at them (founders, one of each pair of close relatives taken
             out) -> lake tables ancestry_sites, ancestry_ref
  model.py   the arithmetic (numpy only), testable on synthetic data
  run.py     one sample (`genomemo ancestry run <id>`) -> lake table ancestry
  groups.py  an extension beside the above, on its own tables and left out of the polygenic-score
             reference: a wider set of reference groups from gnomAD's HGDP + 1000 Genomes callset
             (`genomemo ancestry build-groups`) -> ancestry_groups, ancestry_group_ref; one sample
             (`genomemo ancestry groups <id>`) -> ancestry_group_match. It answers at the level of a
             cluster of groups that cannot be told apart, never a single group.
  group_labels.py   the two projects' group names in both languages
  haplogroups.py    the maternal and paternal lines (`genomemo ancestry haplogroups <id>`) -> haplogroups
"""
