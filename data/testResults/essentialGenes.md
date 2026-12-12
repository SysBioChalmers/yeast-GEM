## Gene essentiality

The model finds 65 of the 159 essential genes of the Stanford deletion collection (41%) and keeps 936 of the 951 viable genes viable (98%). The accuracy over all 1110 genes is 0.902, which is high because most genes are viable; the first percentage is the one that shows how many essential genes the model misses.

![Confusion matrix of gene essentiality](essentialGenes.png)

### Essential in the collection, viable in the model (94)

Single-gene deletions that the model survives and the cells do not.

| Gene | Name |
| --- | --- |
| YAL038W | CDC19 |
| YBL030C | PET9 |
| YBR002C | RER2 |
| YBR004C | GPI18 |
| YBR011C | IPP1 |
| YBR038W | CHS2 |
| YBR070C | ALG14 |
| YBR110W | ALG1 |
| YBR153W | RIB7 |
| YBR192W | RIM2 |
| YBR196C | PGI1 |
| YBR243C | ALG7 |
| YBR252W | DUT1 |
| YBR256C | RIB5 |
| YBR265W | TSC10 |
| ... | 79 more in essentialGenes.tsv |

### Viable in the collection, essential in the model (15)

Single-gene deletions that the cells survive and the model does not.

| Gene | Name |
| --- | --- |
| YBR126C | TPS1 |
| YDR074W | TPS2 |
| YER014W | HEM14 |
| YER026C | CHO1 |
| YGR157W | CHO2 |
| YJR073C | OPI3 |
| YKL067W | YNK1 |
| YKR039W | GAP1 |
| YKR067W | GPT2 |
| YKR072C | SIS2 |
| YMR217W | GUA1 |
| YNL275W | BOR1 |
| YOL122C | SMF1 |
| YOR054C | VHS3 |
| YPL172C | COX10 |

The call for every gene is in [essentialGenes.tsv](essentialGenes.tsv).
