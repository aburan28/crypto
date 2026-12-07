## Ladder (k = round(2^{b/m}))

| m | bits | k | arm | finished | median wall s | median ratio arm/full | arm faster on | A/A max spread | solving degree | median max cols | gate pass |
|--:|--:|--:|:--|--:|--:|--:|--:|--:|:--|--:|--:|
| 4 | 12 | 8 | full | 4/4 | 7.009 |  |  | 0.13 | [2] | 6561 | 4/4 |
| 4 | 12 | 8 | chain | 4/4 | 1.541 | 0.22 | 4/4 | 0.13 | [7] | 11651 | 4/4 |
| 4 | 12 | 8 | tree | 4/4 | 0.487 | 0.07 | 4/4 | 0.13 | [2] | 2746 | 4/4 |
| 4 | 13 | 10 | full | 4/4 | 10.665 |  |  | 0.06 | [2] | 18297 | 4/4 |
| 4 | 13 | 10 | chain | 4/4 | 9.692 | 0.91 | 4/4 | 0.06 | [5] | 31829 | 4/4 |
| 4 | 13 | 10 | tree | 4/4 | 1.300 | 0.12 | 4/4 | 0.06 | [2] | 4297 | 4/4 |
| 4 | 14 | 11 | full | 4/4 | 27.900 |  |  | 0.08 | [2] | 23711 | 4/4 |
| 4 | 14 | 11 | chain | 4/4 | 17.406 | 0.62 | 4/4 | 0.08 | [5] | 74088 | 4/4 |
| 4 | 14 | 11 | tree | 4/4 | 2.354 | 0.08 | 4/4 | 0.08 | [5] | 6506 | 4/4 |
| 4 | 15 | 13 | full | 4/4 | 119.289 |  |  | 0.03 | [2] | 37208 | 4/4 |
| 4 | 15 | 13 | chain | 4/4 | 117.684 | 0.98 | 3/4 | 0.03 | [9] | 161768 | 4/4 |
| 4 | 15 | 13 | tree | 4/4 | 6.502 | 0.05 | 4/4 | 0.03 | [5] | 9811 | 4/4 |
| 4 | 16 | 16 | full | 0/4 | — |  |  | 0.04 | [] |  | 0/4 |
| 4 | 16 | 16 | chain | 0/4 | — |  | 0/0 | 0.04 | [] |  | 0/4 |
| 4 | 16 | 16 | tree | 4/4 | 29.652 |  | 0/0 | 0.04 | [2] | 17961 | 0/4 |

## Mechanism k-sweep (b = 16)

| m | k | k | arm | finished | median wall s | median ratio arm/full | arm faster on | A/A max spread | solving degree | median max cols | gate pass |
|--:|--:|--:|:--|--:|--:|--:|--:|--:|:--|--:|--:|


## Decision rule (frozen)

- m = 3, chain: top compared rungs [] -> split faster: None; split slower: None
- m = 4, chain: top compared rungs [13, 14, 15] -> split faster: False; split slower: False
- m = 4, tree: top compared rungs [13, 14, 15] -> split faster: True; split slower: False
