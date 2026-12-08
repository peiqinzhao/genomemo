"""Ancestry: where a genome sits among reference populations.

  panel.py   build the reference once (`genomemo ancestry build`): the sites used and the
             reference people typed at them (founders, one of each pair of close relatives taken
             out) -> lake tables ancestry_sites, ancestry_ref
  model.py   the arithmetic (numpy only), testable on synthetic data
  run.py     one sample (`genomemo ancestry run <id>`) -> lake table ancestry
"""
