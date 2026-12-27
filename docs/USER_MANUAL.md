# User manual

## Open the page

Go to <https://swapnil11801.github.io/borecheck/>. It works on a phone and needs no account.
Without internet, open `web/index.html` from a copy of this repository.

## Look at one site

1. Tap a circle on the map, choose a site from the list, or use the arrows.
2. **Left chart: the field readings.** Each dot is one reading. A wider electrode distance senses deeper ground.
   The line is what the best estimate of the layers would give.
3. **Right chart: the layers.** The line is the best estimate of resistivity at each depth.
   The shaded band holds 90% of the models that fit the readings. Where the band is wide, the sounding cannot decide.
4. **Drilled column.** At the five sites paired with a drill hole, the coloured column shows what was found: sand or clay and silt.
5. Open **Readings for this site as a table** to see the numbers.

## What the words mean

| Word | Meaning |
|---|---|
| Sounding | One electrical test at the ground surface, with 27 readings at growing electrode distances |
| Resistivity (Ω·m) | How strongly the ground resists electric current. Fresh sand is usually higher than clay; salty water lowers both |
| Score | The chance that a random sand depth gets a higher resistivity than a random clay depth. 0.5 is a coin toss, 1.0 is perfect |
| Brown sand | Oxidised sand, which usually holds water low in arsenic in Matlab |

## What it cannot tell you

It does not say where to put a well, and it contains no water tests. Always test the water of a new well for arsenic.

## Run the analysis yourself

See "Run it" in the [README](../README.md). The layer models take about 7 minutes and the simulated surveys about 6 minutes.
