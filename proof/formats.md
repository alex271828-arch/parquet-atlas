# Formats and conventions

All ordinary text inputs are UTF-8. Tables use a header and either tabs for TSV or commas for CSV. A .gz suffix means gzip. JSONL contains one JSON value per line. The first line of the decagon stream is a header.

## Face words

In a cyclic word a label k stands for the interior angle (1 − 2/k)π. The sum of the reciprocals of the labels must be one. Rotation and reversal of a word are equivalent. Labels specify angles and do not fix lengths.

[words.tsv](input/words.tsv) records the constant rule and the 19 mixed words in the order transcribed from Pryakhin, Lemma 1. [order.tsv](input/order.tsv) uses the order in which the enumeration assigns a finished type to its earliest eligible face. Its first two characters give the ordinal of the pass. The four parametric constructions in [standards.json](input/standards.json) are excluded from the finite total.

[five-order.txt](input/five-order.txt) is the priority prefix of the five-word search. The complete schedule must also cover its complement in the derived collar list. The check here only verifies that priority indices are distinct and in range.

## Data and identity

A labelled dart array gives the corner label, next dart around its face and twin of each dart. Indices start at zero. For the original B, five-word and decagon arrays, the recorded identifier is SHA-256 of the ASCII representation of the tuple of integer triples in the stored order. This checks identity of the stored encodings. Testing isomorphism without a marking also requires minimization over starting darts and both orientations.

Base and core numbers refer to their own local tables. The B parent and count tables require the branch as well as the index. Aggregate family addresses and local indices are different identifiers. A core can have descendants in several passes.

The two inventory files record the byte length and SHA-256 of each payload as distributed, before decompression. Source names are provenance labels only. No original workspace path is opened by the checker.
