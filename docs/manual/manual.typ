// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show: manual.with(subtitle:"One wave in two solvers",opening:[
  A laboratory sends a crest to a numerical wave tank. Both programs draw exactly the same initial surface. A quarter period later one predicts a crest where the other predicts a trough. The factor $exp(-i ω t)$ sends a positive Fourier mode to the right. Its conjugate sends it to the left.

  WaterWaveBase gives the libraries of WaterWaveLab a common language for a wave. The elevation, potential, time and Fourier coefficients have the same meaning on both sides of a calculation. Each solver may represent the field below the surface in its own way.

  This book begins with a test at one gauge. It derives the equations on the surface and the balances that check a transfer, finds the speeds of crests and packets from shallow to deep water, measures the accuracy of their computation, says which simpler model fits a given wave and proves what each of these models keeps constant. A standing wave introduces the solver interface and the file layouts, including unstructured and multi-block meshes. The closing chapters fix the shared contracts for continuous and discrete symmetries, matrix-free tangents, adjoints and Taylor jets, optimal binomial checkpointing, automatic mixed-precision escalation and wave-breaking onset. Five tutorials put these tools to work.

  #v(3mm)
  #drawing("geometry",placement:none,width:97%,caption:[A vertical section through the wave. Elevation is signed. Depth is measured down from still water to the bed. Where a crest passes, the total depth exceeds the still-water depth.]) <fig-geometry>
],guide:[
  #v(5mm)
  *Reading paths.* To exchange a field, begin at @first and check @fourier. For a travel time, use @linear and @scales. To choose a model, look at @fig-limits and read its entry in @models. To add a solver, run the program in @solver. See @advanced for symmetries, linearisations and adjoint checkpointing, @precision for precision and conditioning, and @breaking for onset criteria and dissipation. The five workflows in @tutorials (@tutorial-shoaling, @tutorial-regime, @tutorial-solver, @tutorial-precision and @tutorial-breaking) use the names listed in @names. The web pages give an executable example for each public name.
])

= Which way does the crest go? <first>

Consider a small linear wave. Divide the fields by its amplitude. At time zero let the elevation be $cos x$ on a period $2π$. Give the mode of wavenumber $+1$ the complex coefficient $1\/2$ and its partner the conjugate. In deep water with gravity one, the angular frequency is one. With our choice of phase the coefficient at time $t$ is $exp(-i t)\/2$. Combining the two modes gives $cos(x-t)$. The crest travels to the right (@fig-transfer).

#drawing("transfer",placement:none,width:88%,caption:[The initial cosine and the two predictions a quarter period later. The right gauge at $π\/2$ distinguishes the signs even though the two predictions have the same spectrum of moduli.]) <fig-transfer>

== One number that catches a sign <gauge>

Use Julia 1.10 or later. Follow the installation lines in the WaterWaveBase README, then paste the program. In Julia `cis(θ)` is $cos θ+i sin θ$. The function #name("linear_dispersion") returns a positive frequency for a nonzero wavenumber. The sign belongs to the phase.

#example("sign")

Both calculations have the same mean, the same energy and even the same elevation at the origin for all times. A gauge at the initial crest would therefore miss the mistake. A second way to catch it is to send the surface potential as well. For this rightward wave the initial potential is $sin x$, in units with $g=k=1$. The wave travelling left has the opposite potential. The derivation in @linear explains why.

== What must travel with a state? <transfer>

Send the time and its unit, the coordinate origin and directions, the vertical datum, the lengths and grid sizes, the depth and physical constants. Say whether a field consists of samples, Fourier coefficients or moving nodes. Send a velocity potential with its gauge, or compare it after removing an agreed spatial constant. For a periodic grid transmit the length of the period separately from the sampled coordinates. The right endpoint would duplicate the left one.


#include "fluid.typ"
#include "linear.typ"
#include "regime.typ"
#include "models.typ"
#include "solver.typ"
#include "advanced.typ"
#include "precision.typ"
#include "breaking.typ"
#include "tutorials.typ"
#pagebreak()
= Public names and sources <names>
#reference()
#v(4mm)
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
