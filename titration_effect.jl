### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ cffdf3d0-fad9-11f1-9d0d-47354d60bfa7
md"# The titration effect of specific binding for tetracycline"

# ╔═╡ f9f9f925-0db3-454b-afbb-4c142e1dcdd6
md"
We consider the bacteriostatic model described by the paper \"Classical kinetics can explain complex patterns of antibiotic action\" (Wiesch et *al* 2015), described in Supplementary Section 2.1. Our focus will on how this model creates the inoculum effect of Figure 2 where *Escherichia coli* is exposed to tetracycline.
"

# ╔═╡ 83683b51-2a8a-43a5-b6ee-61cfa0ce1322
md"$$\begin{align*}\frac{\text{Number of antibiotic molecules bound to target}}{\text{Total number of antibiotic molecules}} 
= \frac{T_0\cdot K}{\frac{c_{\text{Tetracycline}}\cdot n_{A}}{M_{m,\text{tetracycline}}}} 
=\\ \frac{
55000\frac{1}{\mathrm{cell}}\cdot 10^{12}\frac{\mathrm{cell}}{\mathrm{L}}
}
{
\frac{
4\frac{\mathrm{mg}}{\mathrm{L}}\cdot 6.022\times 10^{23}\frac{1}{\mathrm{mol}}
}
{444.44 \frac{\mathrm{g}}{\mathrm{mol}}}
}

\approx 0.00101\approx 1\%\end{align*}$$
"

# ╔═╡ cfc933eb-f4af-42f7-95a0-6e0b80b4c540
md"
As we may see, even under conservative assumptions, only one percent of the ribosome targets are bound, meaning that the titration effect from this kind of binding is neglectable.
"

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.4"
manifest_format = "2.1"
project_hash = "71853c6197a6a7f222db0f1978c7cb232b87c5ee"

[deps]
"""

# ╔═╡ Cell order:
# ╠═cffdf3d0-fad9-11f1-9d0d-47354d60bfa7
# ╠═f9f9f925-0db3-454b-afbb-4c142e1dcdd6
# ╠═83683b51-2a8a-43a5-b6ee-61cfa0ce1322
# ╠═cfc933eb-f4af-42f7-95a0-6e0b80b4c540
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
