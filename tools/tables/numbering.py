import re

lu={'Figure 4':'Figure S10','Related to Figure 4; Figure S10':'Related to Figure 3; Figure S10',
    'Related to Figures 3 and 4; Figures S9 and S10':'Related to Figure 3; Figures S9 and S10',
    'Related to Figure 3; Figures S8 and S9':'Related to Figure 3; Figures S8 and S9',
    'Related to Figure 5; Figures S11–S15':'Related to Figures 4–7; Figures S11–S15',
    'Selection of pathways for Figure 7C and 7D':'Selection of pathways for Figures 6C and 6D',
    'Overlap of oral reference species across Figures 5–8':'Overlap of oral reference species across Figures 4–7',
    'A record may contribute to several figures. Counts include all applicable sets within each figure.':
    'Records can contribute to multiple figures. Analysis set denotes study role, not display location. Figure S10 retains the original country analysis sets.',
    'prior_Fig7_flag':'prior_pathway_panel_flag'}
def seven_figure_label(s):
    if s in lu:return lu[s]
    return re.sub(r'(Fig(?:ure )?)([5-8])',lambda m:m[1]+str(int(m[2])-1),s)
