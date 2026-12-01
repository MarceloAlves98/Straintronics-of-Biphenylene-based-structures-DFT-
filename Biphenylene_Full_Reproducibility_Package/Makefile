all: main.pdf supplementary.pdf author_notes.pdf

main.pdf: main.tex sections/*.tex preamble.tex references.bib $(wildcard figures/*.pdf) data/bond_selected_table.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex

supplementary.pdf: supplementary.tex sections/thermodynamics_supplement.tex preamble.tex $(wildcard figures/*.pdf) $(wildcard data/*table*.tex)
	latexmk -pdf -interaction=nonstopmode -halt-on-error supplementary.tex

author_notes.pdf: author_notes.tex preamble.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error author_notes.tex

clean:
	latexmk -c main.tex supplementary.tex author_notes.tex
