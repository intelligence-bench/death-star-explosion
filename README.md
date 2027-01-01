# The medium Death Star explosion

![The station breaking open in white-hot fire](pictures/explosion.jpg)

One shot from the video [Opus 5.6 Blows Up Physics-Accurate Death Star in 4K](https://www.youtube.com/watch?v=vtnj3njyrUo), for you to render yourself and change. Claude Opus 5.6 wrote all of it from scratch in C++ and CUDA: the simulation of the gas and the renderer. There's no game engine, no Blender and no AI-generated video in it.

On a rented RTX PRO 6000, the 4K film took 9 minutes and cost about 40 cents, from an empty machine to the finished file. In 1080p on an RTX 4090 it was 8 minutes and about 11 cents.

![The same station with the blast starting near one side](pictures/one-side.jpg)

*The same code with one setting changed: the blast starts near one side.*

## Let your AI do it

You don't need to know how to code. Open Claude Code in the Claude app, or Codex in the ChatGPT app, and paste the prompt from [intelligencebench.com/death-star/build](https://intelligencebench.com/death-star/build#explosion). It rents the GPU, renders the film, brings it to your computer and switches the machine off again.

If you don't have a Runpod account yet, [the guide](https://intelligencebench.com/runpod) shows how to set it up. Runpod sponsored the video, and I earn a commission if you sign up through [my link](https://get.runpod.io/intel-bench-deathstar).

## Run it yourself

You need Linux, an Nvidia card, and CUDA. On Runpod, the official PyTorch template has all of it.

    bash run.sh preview    small and quick
    bash run.sh final      the whole thing

The film ends up in `out/`. If the connection breaks, it works on by itself. `bash run.sh status` says how far it is. If it was stopped, start it again and it goes on where it was.

| Card | `preview` | `final` |
|---|---|---|
| RTX 4090, 24 GB | 960 x 540, 17 million cells, 3 minutes | 1080p, 33 million cells, 4 minutes |
| RTX PRO 6000, 96 GB | the same, 2 minutes | 4K, 134 million cells, as in the video, 6 minutes |

Give the Pod a volume of 40 GB, mounted at `/workspace`, and get the code there:

    git clone --depth 1 https://github.com/intelligence-bench/death-star-explosion

**On your own card:** it needs 16 GB of memory for the preview and 24 GB for the full film. You need Ubuntu, or Ubuntu in WSL2 on Windows. Install Nvidia's [CUDA Toolkit](https://developer.nvidia.com/cuda-downloads), 12.8 or newer (the one from Ubuntu itself is too old), and `ffmpeg`, `g++` and `zlib1g-dev`. Then run the same commands. Only rented cards have been tested.

## Change it

Open `settings.txt`, change a number, and run `bash run.sh preview` again. Every version gets a film of its own, named after what you changed: with `START = 25 10 0` that is `out/preview_start-25,10,0.mp4`, then `out/final_start-25,10,0.mp4`. `run.sh` prints the exact path.

- `ENERGY`: how much goes off.
- `START`: where it goes off. Near one side, the fire breaks out there first.
- `SEED`: another station, heavier here and lighter there, so the holes appear in other places.
- `TURN`, `ZOOM`: the camera.
- `CELLS`: how finely it is calculated.

The lens in the video was set by hand, picture by picture, for this one blast. For any other version the program moves those settings to when that blast's own light comes, and closes the lens further if it is brighter. That mostly works. The further you go from the video, the less good it may look.

To change more than that, ask an AI agent. The program is in `code/`, and the comments say what each part does.

## What is calculated, and what isn't

**Calculated:** how the blast runs through the station, when and where the hull gives way, how fast everything flies, how hot the gas is, how brightly it shines, and what that light does to everything around it.

**Chosen or left to chance:** how much energy there is and where it starts, what the inside of the station is made of, the exact line of each tear in the hull, and swirls in the fire smaller than the cells (700 m wide at first in the full version). The brightness is as calculated, which no camera could take, so the lens closes by up to 17 stops. Each stop halves the light.

**Different from the program behind the video:** the hull comes as finished pictures (`data/hull`), because drawing its nine million parts takes another program. So you can't rebuild the station itself here, and if you turn the camera far, the hull is less sharp. The video's other shots and the sound are not included.

## Licence

MIT, copyright Intelligence Bench. See `LICENSE`. Use it, change it, share it.

This is a fan-made test. It is not connected with or approved by Lucasfilm or Disney. The Death Star is their design, and the licence covers only the code and files here, not their rights.

Sam, [Intelligence Bench](https://www.youtube.com/@IntelligenceBench)
