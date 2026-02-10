import re
import os, sys, toml, importlib, json
import requests
from typing import Optional, List, Dict
from alive_progress import alive_bar


# Set your API key (option 1: directly in code, option 2: use environment variable)
API_KEY = os.getenv("KIMI_API_KEY", "your_api_key_here")

# API endpoint (example: OpenAI Chat Completions)
API_URL = "http://llm.ai.r-ccs.riken.jp:11434/kimi/v1/chat/completions"

# Define headers
headers = {
    "Content-Type": "application/json",
    "Authorization": f"Bearer {API_KEY}"
}

chat_template = toml.load(prompt.toml)["chat"]    
# Example request payload
#data = {
#    "model": "moonshotai/Kimi-K2-Instruct",   # or another available model
#    "messages": [
#        {"role": "system", "content": "You are a helpful assistant."},
#        {"role": "user", "content": "What is the date today"}
#    ],
#    "temperature": 0.7
#}

# Send request
response = requests.post(API_URL, headers=headers, json=data)

# Handle response
if response.status_code == 200:
    result = response.json()
    reply = result["choices"][0]["message"]["content"]
    print("Model reply:", reply)
else:
    print("Error:", response.status_code, response.text)
