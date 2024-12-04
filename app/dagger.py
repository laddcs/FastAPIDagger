import numpy as np
import torch
from torch import nn
#import matplotlib.pyplot as plt
import scipy.io
from torchvision.transforms import transforms
import random as rnd
from torch.utils.data import DataLoader, Dataset
import os
from torch.autograd import Variable
from scipy.stats import gaussian_kde, entropy
from scipy.integrate import quad
from sklearn import preprocessing
#import convertToMat
#import processNASAData
import sys
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger("Logger")
logger.info("Inside DAGGER")
print(sys.argv)
name_of_file = sys.argv[1]
name_of_variable = sys.argv[2]
# Loading training data >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
truncate = True

'''if name_of_file.endswith('.mat') == False:
    logger.info(f'Converting {name_of_file} to .mat')

    sep = ' ' # Space-delimited data
    #sep = ',' # Commma-delimited data

    column_names = ['unit_number', 'time_in_cycles'] + \
                ['operational_setting_' + str(i) for i in range(1, 4)] + \
                ['sensor_measurement_' + str(i) for i in range(1, 22)] 

    convertToMat.convertToMatCMAPPS(name_of_file, sep, column_names, 'Truncate')
    #convertToMat.convertToMatCMAPPS(name_of_file, sep, column_names, 'Pchip')
    name_of_file = os.path.splitext(name_of_file)[0] + '.mat'
    print(name_of_file)
'''
toy_data = scipy.io.loadmat(name_of_file)

logger.info(toy_data)
data_array = np.float32(toy_data[name_of_variable])
logger.info(data_array.shape)
trans = transforms.Compose([transforms.ToTensor()])
data_tensor = trans(data_array)

# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

# Data normalization >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
data_array = data_array.T
scaler = preprocessing.MinMaxScaler(feature_range=(-1, 1)) 
formatted = scaler.fit(data_array)
normalized = formatted.transform(data_array)

data_array = normalized.T
data_tensor = trans(data_array)

logger.info(data_tensor.shape)
logger.info(data_tensor)

# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

# Parameters set up and initialization >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
#ltnt_space_dimens_possibilities = [256]
#epochs_possibilities = [1500]
#batch_sz_possibilities = [5, 10, 20]
#learn_rate_possibilities = [1e-5, 1e-4, 1e-3, 1e-2]

ltnt_space_dimens = 256
epochs = 1500
batch_sz = 10
learn_rate = 1e-4

gan_tr_steps = 5000 #1000
gan_batch_sz = 10
generator_learn_rate = 5e-5 #1e-4
discriminator_learn_rate = 5e-5 #1e-4
gan_b1 = 0.5 #0.5
gan_b2 = 0.999 #0.999

num_train_pnts = data_array.shape[0]
tme_series_length = data_array.shape[1]

# create autoencoder network
class Autoencoder(nn.Module):
    def __init__(self, epochs, batchSize, learningRate):
        super(Autoencoder, self).__init__()
        # Encoder Network
        self.encoder = nn.Sequential(nn.Linear(tme_series_length, 4096),
                                     nn.ReLU(True),
                                     nn.Linear(4096, 2048),
                                     nn.ReLU(True),
                                     nn.Linear(2048, 1024),
                                     nn.ReLU(True),
                                     nn.Linear(1024, 512),
                                     nn.ReLU(True),
                                     nn.Linear(512, ltnt_space_dimens),
                                     nn.Tanh())
        # Decoder Network
        self.decoder = nn.Sequential(nn.Tanh(), nn.Linear(ltnt_space_dimens, 512),
                                     nn.ReLU(True),
                                     nn.Linear(512, 1024),
                                     nn.ReLU(True),
                                     nn.Linear(1024, 2048),
                                     nn.ReLU(True),
                                     nn.Linear(2048, 4096),
                                     nn.ReLU(True),
                                     nn.Linear(4096, tme_series_length))

        self.epochs = epochs
        self.batchSize = batchSize
        self.learningRate = learningRate

        # Data + Data Loaders
        self.data = data_tensor
        self.dataLoader = torch.utils.data.DataLoader(dataset=self.data,
                                                      batch_size=self.batchSize,
                                                      shuffle=True)

        self.optimizer = torch.optim.Adam(self.parameters(), lr=self.learningRate, weight_decay=1e-5)
        self.criterion = nn.MSELoss()

    def forward(self, x):
        x = self.encoder(x)
        x = self.decoder(x)
        return x

    def trainModel(self):
        for epoch in range(self.epochs):
            for data in self.dataLoader:
                # Predictions
                output = self(data)
                # Calculate Loss
                loss = self.criterion(output, data)
                # Backpropagation
                self.optimizer.zero_grad()
                loss.backward()
                self.optimizer.step()

            logger.info('epoch [{}/{}], loss:{:.8f}'
                  .format(epoch + 1, self.epochs, loss.data))

    def testModel(self):
        for data in self.dataLoader:
            # Predictions
            output = self(data)
            # Calculate Loss
            loss = self.criterion(output, data)
            return output, loss
    
    def RE(self, g):
        for data in self.dataLoader:
            # pick one of the 146 signals
            g_hat = self(data)[:, 0, :]
            g = g[:, 0, :]

            squared_difference = (g - g_hat)**2

            # Sum the squared differences along the appropriate dimensions
            sum_squared_difference = torch.sum(squared_difference, dim=tuple(range(g.ndim)))
            squared_g = torch.sum(g ** 2)
            # Take the square root to get the Euclidean distance
            error = torch.sqrt(sum_squared_difference)
            error = error / torch.sqrt(squared_g)
            return error.item()

    def R1(self, g):
        for data in self.dataLoader:
            g_hat = self(data)[:, 0, :]
            g = g[:, 0, :]

            g_mean = torch.mean(g)
            g_hat_mean = torch.mean(g_hat)

            g_diffs = g - g_mean
            g_hat_diffs = g_hat - g_hat_mean
            
            numerator = torch.sum(g_diffs * g_hat_diffs, dim=tuple(range(g.ndim)))

            g_diffs_squared = g_diffs ** 2
            g_hat_diffs_squared = g_hat_diffs ** 2
            
            sigma_g_diffs_squared = torch.sum(g_diffs_squared, dim=tuple(range(g.ndim)))
            sigma_g_hat_diffs_squared = torch.sum(g_hat_diffs_squared, dim=tuple(range(g.ndim)))
            
            denominator = torch.sqrt(sigma_g_diffs_squared * sigma_g_hat_diffs_squared)

            result = numerator / denominator
            return result.item()


    def encode(self):
        for data in self.dataLoader:
            data_enc = self.encoder(data)
            return data_enc


class DataseTimeSeries(Dataset):  # inherit abstract class - 'Dataset'

    def __init__(self, transform=None):
        self.transform = transform

    def __len__(self):
        return len(self.data)

    def __getitem__(self, index):
        image = self.data.iloc[index, 0]
        if self.transform is not None:
            image = self.transform(image)

        return image


# create generator function
class Generator(nn.Module):
    def __init__(self, output_length: int):
        super(Generator, self).__init__()

        def block(input_features, output_features, normalize=False):
            layers = [nn.Linear(input_features, output_features)]
            if normalize:  # Default
                layers.append(nn.BatchNorm1d(output_features, 0.8))
            layers.append(nn.LeakyReLU(0.2,
                                       inplace=True))  # inplace=True : modify the input directly. It can slightly decrease the memory usage.
            return layers  # return list of layers

        self.model = nn.Sequential(
            *block(32, 64, normalize=False),
            # Asterisk('*') in front of block means unpacking list of layers - leave only values(layers) in list
            *block(64, 96),
            *block(96, 128),
            nn.Linear(128, output_length),
            nn.Tanh()  # result : from -1 to 1
            #nn.Sigmoid()  # result : from 0 to 1
        )

    def forward(self, z):  # z == latent vector(random input vector)
        img = self.model(z)
        #return 1000 * img
        return img

# create discriminator function
class Discriminator(nn.Module):
    def __init__(self, input_length: int):
        super(Discriminator, self).__init__()

        self.model = nn.Sequential(
            nn.Linear(input_length, 128),
            nn.LeakyReLU(0.2, inplace=True), #6.2e-2
            nn.Linear(128, 64),
            nn.LeakyReLU(0.2, inplace=True),  # 6.2e-2
            nn.Linear(64, 1)#,
            #nn.Sigmoid()  # result : from 0 to 1
        )

    def forward(self, img):
        validity = self.model(img)  # Discriminate -> Real? or Fake?
        return validity


def gan_train(true_data, batch_size: int = gan_batch_sz, training_steps: int = gan_tr_steps):
    dataset = true_data
    gan_data_loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=True
    )

    # Models
    generator = Generator(ltnt_space_dimens)
    discriminator = Discriminator(ltnt_space_dimens)

    # Optimizers
    optimizer_G = torch.optim.Adam(generator.parameters(), lr=generator_learn_rate, betas=(gan_b1, gan_b2))
    optimizer_D = torch.optim.Adam(discriminator.parameters(), lr=discriminator_learn_rate, betas=(gan_b1, gan_b2))

    # loss
    adversarial_loss = nn.BCELoss()

    for i in range(training_steps):
        for j, imgs in enumerate(gan_data_loader):  # This code(enumerate) is dealt with once more in the *TEST_CODE below.
            # Used 'tqdm' for showing progress

            # Adversarial ground truths (For more detail, refer *Read_More below)
            valid = torch.Tensor(imgs.size(0), 1).fill_(1.0)
            fake = torch.Tensor(imgs.size(0), 1).fill_(0.0)

            # Configure input
            real_imgs = imgs.type(torch.Tensor)  # As mentioned, it is no longer necessary to wrap the tensor in a Variable.
            # real_imgs = Variable(imgs.type(Tensor)) # requires_grad=False, Default! It's same.

            # ------------
            # Train Generator
            # ------------
            optimizer_G.zero_grad()

            # sample noise 'z' as generator input
            z = torch.Tensor(np.random.normal(0, 1, (
                imgs.shape[0], 32)))  # Random sampling Tensor(batch_size, latent_dim) of Gaussian distribution

            # Generate a batch of images
            gen_imgs = generator(z)

            # Loss measures generator's ability to fool the discriminator
            g_loss = adversarial_loss(discriminator(gen_imgs),
                                      valid)  # torch.nn.BCELoss() compare result(64x1) and valid(64x1, filled with 1)

            g_loss.backward()
            optimizer_G.step()

            # ------------
            # Train Discriminator
            # ------------
            optimizer_D.zero_grad()

            # Measure discriminator's ability to classify real from generated samples
            real_loss = adversarial_loss(discriminator(real_imgs),
                                         valid)  # torch.nn.BCELoss() compare result(64x1) and valid(64x1, filled with 1)
            fake_loss = adversarial_loss(discriminator(gen_imgs.detach()),
                                         fake)  # We are learning the discriminator now. So have to use detach()

            d_loss = (real_loss + fake_loss) / 2

            d_loss.backward()  # If didn't use detach() for gen_imgs, all weights of the generator will be calculated with backward().
            optimizer_D.step()

        logger.info('\t GAN tr. step [{}/{}] - Discr. loss: {:.8f}; Gen. loss: {:.8f}'.format(i+1, training_steps, d_loss, g_loss))

    return gen_imgs


class Opt(object):
    dim = 10
    n_epochs = gan_tr_steps
    batch_size = gan_batch_sz
    lr = generator_learn_rate
    n_cpu = 1
    latent_dim = 32
    img_size = 28
    channels = 1
    n_critic = 5
    clip_value = 0.01
    sample_interval = 400
opt = Opt()

def wassertein_gan_train(true_data, batch_size: int = gan_batch_sz, training_steps: int = gan_tr_steps):
    dataset = true_data
    gan_data_loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=True
    )

    cuda = True if torch.cuda.is_available() else False
    Tensor = torch.cuda.FloatTensor if cuda else torch.FloatTensor

    # Initialize generator and discriminator
    generator = Generator(ltnt_space_dimens)
    discriminator = Discriminator(ltnt_space_dimens)

    # Optimizers
    generator_optimizer = torch.optim.RMSprop(generator.parameters(), lr=opt.lr)
    discriminator_optimizer = torch.optim.RMSprop(discriminator.parameters(), lr=opt.lr)

    # ----------
    #  Training
    # ----------
    batches_done = 0
    for epoch in range(opt.n_epochs):
        #print('Epoch ' + str(epoch) + ' training...', end='\n')
        for j, (imgs) in enumerate(gan_data_loader):
            real_imgs = Variable(imgs.type(Tensor))
            # train Discriminator
            discriminator_optimizer.zero_grad()
            # sample noise as generator input
            z = Variable(Tensor(np.random.normal(0, 1, (imgs.shape[0], opt.latent_dim))))
            # generate a batch of images
            fake_imgs = generator(z).detach()
            # Adversarial loss
            discriminator_loss = torch.mean(discriminator(fake_imgs)) - torch.mean(discriminator(real_imgs))
            discriminator_loss.backward()
            discriminator_optimizer.step()
            # clip weights of discriminator
            for p in discriminator.parameters():
                p.data.clamp_(-opt.clip_value, opt.clip_value)
            # train the generator every n_critic iterations
            if j % opt.n_critic == 0:
                # train Generator
                generator_optimizer.zero_grad()
                # generate a batch of fake images
                critics_fake_imgs = generator(z)
                # Adversarial loss
                generator_loss = -torch.mean(discriminator(critics_fake_imgs))
                generator_loss.backward()
                generator_optimizer.step()
            batches_done += 1

        logger.info('\t Wass. GAN tr. step [{}/{}] - Discr. loss: {:.8f}; Gen. loss: {:.8f}'.format(epoch + 1, training_steps, discriminator_loss, generator_loss))

    return critics_fake_imgs, generator

def mean_n_stDev_signal(signals_array): # Just returns mean and standard deviation of a given array
    logger.info(signals_array.shape)
    mean_sgnl = np.average(signals_array, axis=0)
    std_sgnl = np.std(signals_array, axis=0)

    return mean_sgnl, std_sgnl

def mean_n_var_signal(signals_array): # Just returns mean and standard deviation of a given array
    logger.info(signals_array.shape)
    mean_sgnl = np.average(signals_array, axis=0)
    var_sgnl = np.var(signals_array, axis=0)

    return mean_sgnl, var_sgnl

def normalize0To1(arr):
    arr_norm = (arr-np.min(arr))/(np.max(arr)-np.min(arr))
    return arr_norm


def kl_divergence(p, q):
    epsilon = 1e-10  # Small constant to avoid division by zero and log(0)
    q = q + epsilon  # Ensure q is strictly positive
    p = np.maximum(p, epsilon)  # Ensure p is strictly positive, though maintaining the original check
    return np.sum(np.where(p != 0, p * np.log(p / q), 0))

def KL(P,Q):
    """ Epsilon is used here to avoid conditional code for
    checking that neither P nor Q is equal to 0. """
    epsilon = 0.00001

    # You may want to instead make copies to avoid changing the np arrays.
    P = P+epsilon
    Q = Q+epsilon

    divergence = np.sum(P*np.log(P/Q))
    return divergence

def fourier(sample):
    # Compute the discrete Fourier transform (DFT)
    dft_result = np.fft.fft(sample)

    # Compute the frequencies corresponding to the DFT result
    frequencies = np.fft.fftfreq(len(sample), d=0.001)  # Sampling rate is 1 millisecond

    # Keep only the positive frequencies
    positive_frequencies_mask = frequencies > 0
    frequencies = frequencies[positive_frequencies_mask]
    normalized_dft = 2.0 * np.abs(dft_result[positive_frequencies_mask]) / len(sample)
    return frequencies, normalized_dft

def calculate_differential_entropy(data, bw_method='scott'):
    """
    Calculate the differential entropy of a 1D numpy array using Kernel Density Estimation.

    Parameters:
    - data: 1D numpy array of data points.
    - bw_method: Method to use for bandwidth selection in KDE. Default is 'scott'.

    Returns:
    - differential_entropy: The estimated differential entropy of the data.
    """
    # Estimate the PDF using KDE
    kde = gaussian_kde(data, bw_method=bw_method)
    
    # Define the integrand for calculating differential entropy
    def integrand(x):
        pdf_val = kde(x)
        # Ensure positive PDF values to avoid log(0)
        return -pdf_val * np.log(pdf_val + np.finfo(float).eps)
    
    # Numerically integrate to calculate differential entropy
    # Using a range for integration based on data range might be more practical
    lower_bound, upper_bound = np.min(data), np.max(data)
    differential_entropy, _ = quad(integrand, lower_bound, upper_bound)
    
    return differential_entropy


def mean_absolute_percentage_error(true_values, predicted_values):
    """
    Calculate the mean absolute percentage error (MAPE) between two arrays of true and predicted values.
    
    Parameters:
    - true_values: array-like, true values.
    - predicted_values: array-like, predicted values.
    
    Returns:
    - mape: Mean absolute percentage error as a float.
    """
    true_values = np.array(true_values)
    predicted_values = np.array(predicted_values)
    
    # Avoid division by zero and handle it as per requirement
    # Here, replace 0s in true_values with a very small number to avoid division by zero
    true_values = np.where(true_values == 0, np.finfo(float).eps, true_values)
    
    mape = np.mean(np.abs((true_values - predicted_values) / true_values)) * 100
    
    return mape

if __name__ == '__main__':
    #name_of_model_file = 'trained_ae_150_envelope.pt'
    #name_of_model_file = 'trained_ae_1000_ae_tanh.pt'
    #name_of_model_file = 'trained_ae_NASA_sensor_{}.pt'.format(name_of_variable)
    #name_of_model_file = 'trained_ae_systemID.pt'
    name_of_model_file = 'trained_ae_{}.pt'.format(name_of_variable)

    # Initialize Autoencoder
    model = Autoencoder(epochs, batch_sz, learn_rate)
    if torch.cuda.is_available():  
        dev = "cuda:0" 
    else:  
        dev = "cpu"  
    model.to(torch.device(dev))
    #key = f'Latent space dimensions: {ltnt_space_dimens}, Epochs: {epochs}, Batch size: {batch_sz}, Learn rate: {learn_rate}'
    #trainable_params = sum(p.numel() for p in model.parameters() if p.requires_grad)
    
    if os.path.isfile(name_of_model_file):
        state_dict = torch.load(name_of_model_file)
        model.load_state_dict(state_dict)
        model.eval()
    else:
        model.trainModel()
        # Testing autoencoder
        #torch.save(model.state_dict(), name_of_model_file)
    # Saving encoded toy data for training GAN
    data_enc = model.encode()
    logger.info(data_enc)

    logger.info(data_tensor.shape)
    logger.info(type(data_tensor))
    logger.info(data_tensor)
    #compare output and data_tensor

    data_enc_array = data_enc.detach().numpy().reshape(num_train_pnts, ltnt_space_dimens) # mapping to smaller dimensions
    decoded_data = model.decoder(data_enc) #decode
    output, loss = model.testModel()
    logger.info(output)
    logger.info(output.shape)
    logger.info(type(output))
    output_array = torch.squeeze(output).detach().numpy()
    loss = loss.detach().numpy()

    in_out_signal_ind = rnd.randint(0, num_train_pnts-1)
    #in_out_signal_ind = 1
    print(in_out_signal_ind)

    # Saving encoded toy data for training GAN
    data_enc = model.encode()
    data_enc_array = data_enc.detach().numpy().reshape(num_train_pnts, ltnt_space_dimens)

    # Plotting data in latent space
    #in_out_signal_ind = rnd.randint(0, num_train_pnts-1)
    print(in_out_signal_ind)

    means, stdevs = mean_n_stDev_signal(data_enc_array)

    btch_sz = num_train_pnts
    generated_data, generator_instance = wassertein_gan_train(data_enc_array)
    # Fake data
    noise = torch.Tensor(np.random.normal(0, 1, (btch_sz, 32)))
    # Make Fake data
    generated_data = generator_instance(noise)

    os.makedirs('results', exist_ok=True)
    np.save(os.path.join('results', 'generatedData_{}.npy'.format(name_of_variable)), generated_data.detach().numpy())
        
    decoded_data = model.decoder(generated_data)

    np.savetxt(os.path.join('results', 'fakeData_{}.csv'.format(name_of_variable)), decoded_data.detach().numpy(), delimiter=',')
