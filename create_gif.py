"""
Universe Animation GIF Generator

This script compiles the animation frames into a single GIF file.
"""
import os
import glob
from PIL import Image
import numpy as np

def create_gif(frame_folder='results/animation', output_file='results/universe_expansion.gif', duration=300):
    """
    Create a GIF animation from the frames.
    
    Parameters:
    -----------
    frame_folder : str
        Directory containing the frame images
    output_file : str
        Path to save the GIF file
    duration : int
        Duration of each frame in milliseconds
    """
    print(f"Looking for frames in {frame_folder}")
    
    # Get list of frames
    frames = sorted(glob.glob(os.path.join(frame_folder, "universe_frame_*.png")))
    
    if not frames:
        print("No frames found!")
        return
    
    print(f"Found {len(frames)} frames")
    
    # Load all frames
    images = []
    for frame in frames:
        img = Image.open(frame)
        images.append(img)
    
    # Save as GIF
    print(f"Creating GIF animation with {len(images)} frames...")
    
    # Resize images to reduce file size if they're too large
    if images[0].width > 800:
        for i in range(len(images)):
            images[i] = images[i].resize((800, 800), Image.LANCZOS)
    
    images[0].save(
        output_file,
        save_all=True,
        append_images=images[1:],
        optimize=True,
        duration=duration,
        loop=0
    )
    
    print(f"GIF animation saved to {output_file}")

if __name__ == "__main__":
    print("Starting GIF generator...")
    try:
        create_gif()
        print("GIF creation completed successfully!")
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
