conda create -n biobert_env python=3.8 -y
conda activate biobert_env

conda install pytorch torchvision torchaudio pytorch-cuda=11.7 -c pytorch -c nvidia -y

pip install transformers pandas numpy
