# Private held-out inputs

Generated with CPython 3.9.6 and seed `0x8ac31b765f902dd7` after freezing Protocol.md at SHA-256 `41f8153aa9932c452289eaa0e06b281e5369836873556563ce0de8a3fffce8ad`. Run `python3 generate.py` to reproduce or verify. The generator refuses to replace changed files. No solver, reference or timing was used.

The design fixes the dimension, repeat window, class, singleton range and parity before sampling. Distinct repeats are sampled uniformly without replacement subject to parity and the small total-order limit. Parameters use a grid with spacing 2⁻²⁰. Markov tuples are sorted by ratio and filtered for both inequalities. Each non-Markov case has a rise between interior coordinates 2 and 3. Case04 fixes extremes for an eightfold singleton spread and more than twofold spread in every other parameter family. Tiny means all singletons are at most 2⁻¹³. Case10 is the extra Hermite case.

The checks use exact rational arithmetic on the serialized decimals, test exact binary64 representation and verify all group constraints.

| Case | n | Min | Max | Total | Markov | Singletons |
|---|---:|---:|---:|---:|---|---|
| case01 | 3 | 22 | 31 | 78 | yes | regular |
| case02 | 4 | 59 | 88 | 313 | no | tiny |
| case03 | 6 | 78 | 132 | 616 | yes | weak |
| case04 | 5 | 114 | 187 | 723 | no | regular |
| case05 | 5 | 18385 | 27800 | 107353 | yes | tiny |
| case06 | 6 | 25720 | 42471 | 197346 | no | regular |
| case07 | 3 | 45021 | 56241 | 147381 | yes | regular |
| case08 | 4 | 55328 | 93918 | 304824 | no | weak |
| case09 | 5 | 71599 | 123984 | 516131 | yes | weak |
| case10 | 4 | 468152 | 612883 | 2185427 | yes | tiny |
| case11 | 5 | 804158 | 1556780 | 5932689 | no | regular |
| case12 | 3 | 1526506 | 2544362 | 5647232 | yes | regular |
| case13 | 5 | 4936453 | 7544230 | 31901860 | yes | weak |
| case14 | 4 | 17068077 | 32724466 | 92968487 | no | tiny |

## SHA-256

```
adaed7cad19c4b249bc62b63b53a92864a5050e66d5f5c6ed00c3f78a643025c  generate.py
9b2712d21c20eb09d0358eb60017a6c9dc0043f0573a8e3e322343aaacbb88a4  case01.txt
b75a452f6889070d86e81df0c86eea213db668a311eb0621036a8574d34a4b03  case02.txt
d6ca42b959a129626dfbf3a27fcbb87d8e6f8381c0e092f8a2ca3ed67df9acea  case03.txt
eecd5b0eb0f056744e51beae62a932be9ed66e7f63a7b59d0fb07ca6ea4c18af  case04.txt
eba58f81b41f02bb3f3f809e561aacbd1ae1a6843be1cabd0de03077a0ba2392  case05.txt
f3607a274f44dccc6850341bf7d40512a147979af7f9a1bde28450f12a498467  case06.txt
ae830ec2992aff40279c379cfce10f0e868aed87428b7da93da4e084c46dc0af  case07.txt
c1a57ac1f53ebf8e059c3c4457db595182060b9e270dc5fae67604c22091f358  case08.txt
36e35189a7539f05956ecea235e29b56a692c1f6c474f2bcbece2e206fd6c191  case09.txt
bbd26f270f326b9d2f0270816a413957cc492c203c8912ff9f71fb4533f9daea  case10.txt
e9215b18c293d49bb3b2420af5a142c0f9ee5bf706782ffdd080f70fe25a94f4  case11.txt
0e99794298c252d06b1b858b08bfa6b66f4150869ad613832ba273812cedd687  case12.txt
2230d3e024fa2b98511b063d9a7291e5468615225da0fab2ba8e83a067055184  case13.txt
ca571d2fea80be855fe0a760c7918ebcbf82c32fb56c49a7bcf148b64e9a990c  case14.txt
2891e482a55349c1b3b49b8e5cd5b5a62d42e687cf49e7321c88eb1c2ae057a2  hermite_extra.txt
```
