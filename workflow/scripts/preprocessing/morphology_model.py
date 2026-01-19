from torchvision.models import inception_v3, Inception_V3_Weights
# from huggingface_hub import login, hf_hub_download
# from transformers import AutoImageProcessor, ViTModel, AutoModel
# from collections import OrderedDict
from torchvision import transforms
import torch.nn.functional as F
# import pandas as pd
# import scanpy as sc
# import numpy as np
import torch
# import json
import timm
# import glob
# import sys
import os

def get_morphology_model_and_preprocess(model_name, device):
    if model_name == "uni2h":
        local_dir = "/cluster/work/grlab/projects/projects2025-bsc-thesis-multi-slide-st-rep/projects/UNI/assets/ckpts/uni2-h/"
        timm_kwargs = {
            'model_name': 'vit_giant_patch14_224',
            'img_size': 224, 
            'patch_size': 14, 
            'depth': 24,
            'num_heads': 24,
            'init_values': 1e-5, 
            'embed_dim': 1536,
            'mlp_ratio': 2.66667*2,
            'num_classes': 0, 
            'no_embed_class': True,
            'mlp_layer': timm.layers.SwiGLUPacked, 
            'act_layer': torch.nn.SiLU, 
            'reg_tokens': 8, 
            'dynamic_img_size': True
        }
        morphology_model = timm.create_model(
            pretrained=False, **timm_kwargs
        )
        morphology_model.load_state_dict(torch.load(os.path.join(local_dir, "pytorch_model.bin"), map_location="cpu"), strict=True)
        preprocess = transforms.Compose(
            [
                transforms.ToPILImage(),
                transforms.ToTensor(),
                transforms.Resize(224, antialias=True),
                transforms.Normalize(mean=(0.485, 0.456, 0.406), std=(0.229, 0.224, 0.225)),
            ]
        )
        feature_dim = 1536
    
    elif model_name == "inception":
        weights = Inception_V3_Weights.DEFAULT
        morphology_model = inception_v3(weights=weights)
        morphology_model.fc = torch.nn.Identity()

        morphology_model.eval()

        preprocess = transforms.Compose([
            transforms.ToTensor(),
            weights.transforms(antialias=True),
        ])

        feature_dim = 2048
    return morphology_model, preprocess, feature_dim