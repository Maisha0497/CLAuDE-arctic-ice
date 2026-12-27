# Arctic sea ice in CLAuDE

By Maisha Mahboob. An experiment with [CLAuDE](https://github.com/Planet-Factory/claude), the simplified climate model by Simon Clark and the Planet Factory team. The model is their work; this folder adds two plotting scripts and the results of my runs.

![Simulated Arctic sea ice](arctic_globe.gif)

## What I found

Three simulated years of `examples/earth.toml`, looking at the final year:

- The seasonal timing is reasonable: north of 70N the surface reaches melting in June and July, and the ice is thinnest in August and September.
- There is far too much ice. The Norwegian Sea stays frozen even in October, and in April the ice reaches Britain.
- The ice is too thick (about 3.7 to 4.75 m on average north of 70N) and was still thickening at the end, so this is not a settled climate.

The project already documents this bias and its cause in [NEXT_STEPS.md](../NEXT_STEPS.md), section 5: by default there is no ocean heat transport, and the ice scheme has no ocean heat under the ice and no limit to its thickness. My run shows the same bias; I did not test the cause myself.

![Ice thickness, cover and surface temperature](arctic_ice.png)

## Limits

- Model pixels are about 650 km wide. The sharp coastlines on the globe come from a separate, finer map.
- Each point is a snapshot, not a monthly mean.

## Flat planet: day 10 and day 120

`flat_planet_day010.png` and `flat_planet_day120.png` are from an idealised flat, all-land planet (1200 pixels, no spin-up, other settings default). The run starts at the northern spring equinox, so the change shows both model spin-up and the seasons. Colour scales and arrow lengths differ between the two.

## Run it

From the `model` folder:

    python main.py examples/earth.toml
    python ../arctic_ice/plot_arctic_ice.py output_earth
    python ../arctic_ice/plot_arctic_globe.py output_earth
