"""Reader names for the reference groups of `groups.py`, in Chinese and English.

Every name here is the name the dataset gives the group it sampled: the 1000 Genomes population codes
with the project's own descriptions (IGSR), and the HGDP population labels as Bergstrom et al. 2020
revised them (gnomAD's HGDP + 1000 Genomes release uses those). They are labels of a sampled group,
never a statement about a person: the wording around them always says "most similar to the reference
people of <group> in this dataset".

Nothing is translated loosely: a Chinese name is the usual Chinese rendering of the dataset's own
label, and the code stays visible beside it wherever a reader sees it. A group this table does not
know is shown by its code in both languages.
"""

from __future__ import annotations

from ..i18n import T

# code -> (Chinese, English). The English side is the dataset's own label, written out.
GROUP_NAMES: dict[str, tuple[str, str]] = {
    # 1000 Genomes populations (codes and descriptions from IGSR)
    "ACB": ("巴巴多斯的非洲加勒比人", "African Caribbean in Barbados"),
    "ASW": ("美国西南部的非洲裔", "African ancestry in the southwestern USA"),
    "BEB": ("孟加拉国的孟加拉人", "Bengali in Bangladesh"),
    "CDX": ("云南西双版纳傣族", "Chinese Dai in Xishuangbanna"),
    "CEU": ("美国犹他州的北欧和西欧裔", "Utah residents of northern and western European ancestry"),
    "CHB": ("北京汉族", "Han Chinese in Beijing"),
    "CHS": ("南方汉族", "Southern Han Chinese"),
    "CLM": ("哥伦比亚麦德林人", "Colombian in Medellin"),
    "ESN": ("尼日利亚埃桑人", "Esan in Nigeria"),
    "FIN": ("芬兰人", "Finnish in Finland"),
    "GBR": ("英国英格兰和苏格兰人", "British in England and Scotland"),
    "GIH": ("美国休斯敦的印度古吉拉特人", "Gujarati Indian in Houston"),
    "GWD": ("冈比亚的曼丁卡人", "Gambian in the Western Division, Mandinka"),
    "IBS": ("西班牙伊比利亚人", "Iberian populations in Spain"),
    "ITU": ("英国的印度泰卢固人", "Indian Telugu in the UK"),
    "JPT": ("东京日本人", "Japanese in Tokyo"),
    "KHV": ("越南胡志明市京族", "Kinh in Ho Chi Minh City"),
    "LWK": ("肯尼亚的卢希亚人", "Luhya in Webuye, Kenya"),
    "MSL": ("塞拉利昂的门德人", "Mende in Sierra Leone"),
    "MXL": ("美国洛杉矶的墨西哥裔", "Mexican ancestry in Los Angeles"),
    "PEL": ("秘鲁利马人", "Peruvian in Lima"),
    "PJL": ("巴基斯坦拉合尔的旁遮普人", "Punjabi in Lahore"),
    "PUR": ("波多黎各人", "Puerto Rican in Puerto Rico"),
    "STU": ("英国的斯里兰卡泰米尔人", "Sri Lankan Tamil in the UK"),
    "TSI": ("意大利托斯卡纳人", "Toscani in Italy"),
    "YRI": ("尼日利亚伊巴丹的约鲁巴人", "Yoruba in Ibadan, Nigeria"),
    # HGDP populations, East Asia
    "Cambodian": ("柬埔寨人", "Cambodian"),
    "Dai": ("傣族", "Dai"),
    "Daur": ("达斡尔族", "Daur"),
    "Han": ("汉族", "Han"),
    "Hezhen": ("赫哲族", "Hezhen"),
    "Japanese": ("日本人", "Japanese"),
    "Lahu": ("拉祜族", "Lahu"),
    "Miao": ("苗族", "Miao"),
    "Mongolian": ("蒙古族", "Mongolian"),
    "Naxi": ("纳西族", "Naxi"),
    "NorthernHan": ("北方汉族", "Northern Han"),
    "Oroqen": ("鄂伦春族", "Oroqen"),
    "She": ("畲族", "She"),
    "Tu": ("土族", "Tu"),
    "Tujia": ("土家族", "Tujia"),
    "Uygur": ("维吾尔族", "Uygur"),
    "Xibo": ("锡伯族", "Xibo"),
    "Yakut": ("雅库特人", "Yakut"),
    "Yi": ("彝族", "Yi"),
    # HGDP, Central and South Asia
    "Balochi": ("俾路支人", "Balochi"),
    "Brahui": ("布拉胡伊人", "Brahui"),
    "Burusho": ("布鲁绍人", "Burusho"),
    "Hazara": ("哈扎拉人", "Hazara"),
    "Kalash": ("卡拉什人", "Kalash"),
    "Makrani": ("马克兰人", "Makrani"),
    "Pathan": ("普什图人", "Pathan"),
    "Sindhi": ("信德人", "Sindhi"),
    # HGDP, Europe
    "Adygei": ("阿迪格人", "Adygei"),
    "Basque": ("巴斯克人", "Basque"),
    "BergamoItalian": ("意大利贝加莫人", "Bergamo Italian"),
    "French": ("法国人", "French"),
    "Orcadian": ("奥克尼人", "Orcadian"),
    "Russian": ("俄罗斯人", "Russian"),
    "Sardinian": ("撒丁人", "Sardinian"),
    "Tuscan": ("托斯卡纳人", "Tuscan"),
    # HGDP, Middle East
    "Bedouin": ("贝都因人", "Bedouin"),
    "Druze": ("德鲁兹人", "Druze"),
    "Mozabite": ("莫扎布人", "Mozabite"),
    "Palestinian": ("巴勒斯坦人", "Palestinian"),
    # HGDP, Africa
    "BantuKenya": ("肯尼亚的班图人", "Bantu Kenya"),
    "BantuSouthAfrica": ("南非的班图人", "Bantu South Africa"),
    "Biaka": ("比亚卡人", "Biaka"),
    "Mandenka": ("曼丁卡人", "Mandenka"),
    "Mbuti": ("姆布蒂人", "Mbuti"),
    "San": ("桑人", "San"),
    "Yoruba": ("约鲁巴人", "Yoruba"),
    # HGDP, the Americas
    "Colombian": ("哥伦比亚人", "Colombian"),
    "Karitiana": ("卡里蒂亚纳人", "Karitiana"),
    "Maya": ("玛雅人", "Maya"),
    "Pima": ("皮马人", "Pima"),
    "Surui": ("苏鲁伊人", "Surui"),
    # HGDP, Oceania
    "Bougainville": ("布干维尔人", "Bougainville"),
    "PapuanHighlands": ("巴布亚高地人", "Papuan Highlands"),
    "PapuanSepik": ("巴布亚塞皮克人", "Papuan Sepik"),
}

# The callset's own continental region labels.
REGION_NAMES: dict[str, tuple[str, str]] = {
    "AFR": ("非洲", "Africa"),
    "AMR": ("美洲", "the Americas"),
    "CSA": ("中亚和南亚", "Central and South Asia"),
    "EAS": ("东亚", "East Asia"),
    "EUR": ("欧洲", "Europe"),
    "MID": ("中东", "the Middle East"),
    "OCE": ("大洋洲", "Oceania"),
}

PROJECT_NAMES: dict[str, tuple[str, str]] = {
    "HGDP": ("人类基因组多样性计划（HGDP）", "Human Genome Diversity Project (HGDP)"),
    # the Chinese name writes the number as 千, so the English name is given with it as well
    "1000 Genomes": ("千人基因组计划（1000 Genomes Project）", "1000 Genomes Project"),
}


def group_name(code: str) -> str:
    """The group's name in the reader's language; an unknown code is shown as it is."""
    pair = GROUP_NAMES.get(code)
    return T(*pair) if pair else code


def cluster_name(cluster: str) -> str:
    """A cluster written for a reader: its groups in the order the build chose, in the reader's language.

    The stored name joins them with "+" (`ancestry_groups.cluster`); a sentence reads better with the
    language's own list separator, and a group of one keeps its plain name.
    """
    return T("、", " + ").join(group_name(c) for c in cluster.split("+"))


def region_name(code: str) -> str:
    pair = REGION_NAMES.get(code)
    return T(*pair) if pair else code


def project_name(code: str) -> str:
    pair = PROJECT_NAMES.get(code)
    return T(*pair) if pair else code
