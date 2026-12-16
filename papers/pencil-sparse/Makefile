TEX := sparse.tex
SECTIONS := rules.tex lower.tex raw.tex strips.tex trap.tex dense.tex cost.tex cover.tex occupancy.tex continuation.tex universal.tex epochs.tex masks.tex guard.tex fallback.tex scan.tex audit.tex controls.tex affine.tex thin.tex deduction.tex reference.tex lift.tex local.tex animals.tex region.tex design.tex dict.tex policies.tex exposure.tex span.tex risk.tex truncate.tex means.tex ledger.tex search.tex
BIB :=
ASSETS :=
include ../paper.mk

.PHONY: compact
compact: check
	gs -q -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -dCompatibilityLevel=1.5 -dSubsetFonts=true -sOutputFile=compact.pdf sparse.pdf
	mv compact.pdf sparse.pdf
